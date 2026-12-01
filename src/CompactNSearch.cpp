
#include <CompactNSearch>
#include "../extern/libmorton/libmorton/include/morton.h"

#include <iostream>
#include <numeric>
#include <array>
#include <cstdint>
#include <limits>
#include <algorithm>
#include <functional>

// Optional AVX2 version of the distance test in query() (CMake option USE_AVX2).
// It is only available in single precision: there, 8 candidates are tested per
// instruction, which makes the query about 1.45x faster than the scalar loop.
#if defined(USE_AVX2) && !defined(USE_DOUBLE)
#define CNS_AVX2_FLOAT
#include <immintrin.h>
namespace
{
// compress_lut[m] lists the positions of the set bits of the 4-bit mask m, packed to
// the front (the remaining entries are unused). Used to pack the indices of the
// candidates within the search radius without branches.
alignas(16) const int compress_lut[16][4] = {
	{0,0,0,0}, {0,0,0,0}, {1,0,0,0}, {0,1,0,0},
	{2,0,0,0}, {0,2,0,0}, {1,2,0,0}, {0,1,2,0},
	{3,0,0,0}, {0,3,0,0}, {1,3,0,0}, {0,1,3,0},
	{2,3,0,0}, {0,2,3,0}, {1,2,3,0}, {0,1,2,3} };
}
#endif

// ======================================================================================
// Overview of the algorithm
// ======================================================================================
//
// Spatial grid
//   Space is divided into cubic cells whose edge length equals the search radius r.
//   A cell is identified by its integer coordinates (HashKey). Since the edge length is r,
//   all neighbors of a point lie in the point's own cell or in one of the 26 adjacent
//   cells (a 3x3x3 block of cells).
//
// Data structures (see CompactNSearch.h, DataStructures.h, PointSet.h)
//   m_entries  vector of all non-empty (or not yet erased) cells. Each HashEntry stores
//              its key, the ids of the points inside the cell and the number of points
//              that search for neighbors (n_searching_points).
//   m_map      hash map: cell key -> index of the cell in m_entries. Only cells that
//              exist are stored, so memory does not depend on the size of the domain.
//   m_keys     per point set: the cell of each point in the current step,
//   m_old_keys per point set: the cell of each point in the previous step.
//
// Invariants
//   - every point is stored in exactly one cell (the one given by m_keys),
//   - m_map[m_entries[e].key] == e for every cell e,
//   - n_searching_points of a cell counts its points whose point set searches neighbors.
//
// One call of find_neighbors()
//   1. update_point_sets(): compute the new cell of every point (parallel) and move the
//      points that changed their cell (serial, incremental). Empty cells are removed if
//      erase_empty_cells was set.
//   2. update_activation_table(): recount n_searching_points if the activation table
//      changed.
//   3. query(): search the neighbors of all points. Each thread processes whole cells and
//      writes only to the neighbor lists of the points inside its own cells ("gather"),
//      so no synchronization is needed. See the comments in query() for details.
// ======================================================================================

namespace CompactNSearch
{
namespace
{
// Determines Morten value according to z-curve.
inline uint_fast64_t
z_value(HashKey const& key)
{
	return morton3D_64_encode(
			static_cast<uint_fast32_t>(static_cast<int64_t>(key.k[0]) -
									  (std::numeric_limits<int>::lowest() + 1)),
			static_cast<uint_fast32_t>(static_cast<int64_t>(key.k[1]) -
									  (std::numeric_limits<int>::lowest() + 1)),
			static_cast<uint_fast32_t>(static_cast<int64_t>(key.k[2]) -
									  (std::numeric_limits<int>::lowest() + 1))
	);
}
}


NeighborhoodSearch::NeighborhoodSearch(Real r, bool erase_empty_cells)
	: m_r2(r * r), m_inv_cell_size(static_cast<Real>(1.0 / r))
	, m_erase_empty_cells(erase_empty_cells)
	, m_initialized(false)
{
	if (r <=  0.0)
	{
		std::cerr << "WARNING: Neighborhood search may not be initialized with a zero or negative"
			<< " search radius. This may lead to unexpected behavior." << std::endl;
	}
}

// Computes triple index to a world space position x.
HashKey
NeighborhoodSearch::cell_index(Real const* x) const
{
	HashKey ret;
	for (unsigned int i = 0; i < 3; ++i)
	{
		if (x[i] >= 0.0) ret.k[i] = static_cast<int>(m_inv_cell_size * x[i]);
		else ret.k[i] = static_cast<int>(m_inv_cell_size * x[i]) - 1;
	}
	return ret;
}

// Determines permutation table for point array.
void
NeighborhoodSearch::z_sort()
{
	for (PointSet& d : m_point_sets)
	{
		d.m_sort_table.resize(d.n_points());
		std::iota(d.m_sort_table.begin(), d.m_sort_table.end(), 0);

		std::sort(d.m_sort_table.begin(), d.m_sort_table.end(),
			[&](unsigned int a, unsigned int b)
		{
			return z_value(cell_index(d.point(a))) < z_value(cell_index(d.point(b)));
		});
	}
	m_initialized = false;
}


// Builds the hash table and the cell array from scratch.
//
// Called on the first update and whenever m_initialized was reset (e.g. after z_sort(),
// set_radius() or a change of the activation table via set_active()).
// Afterwards, every point is stored in exactly one cell and m_keys == m_old_keys holds
// for all points.
void
NeighborhoodSearch::init()
{
	m_entries.clear();
	m_map.clear();

	for (unsigned int j = 0; j < m_point_sets.size(); ++j)
	{
		PointSet& d = m_point_sets[j];
		int const n_points = static_cast<int>(d.n_points());

		// Step 1 (parallel): compute the cell of every point. Each iteration only writes
		// to its own array element, so no synchronization is needed.
#pragma omp parallel for schedule(static)
		for (int i = 0; i < n_points; i++)
		{
			d.m_keys[i] = d.m_old_keys[i] = cell_index(d.point(i));
		}

		// Step 2 (serial): insert the points into their cells. This modifies the hash map
		// and m_entries, which are not thread-safe. Whether point set j searches for
		// neighbors does not depend on the point, so it is evaluated only once.
		bool const searching = m_activation_table.is_searching_neighbors(j);
		for (unsigned int i = 0; i < static_cast<unsigned int>(n_points); i++)
		{
			add_to_cell(d.m_keys[i], { j, i }, searching);
		}
	}

	m_initialized = true;
}

// Inserts point 'id' into the cell with the given key. If the cell does not exist yet,
// a new cell is appended to m_entries and registered in the hash map.
// 'searching' must be true if the point set of 'id' searches for neighbors; in this case
// the counter n_searching_points of the cell is incremented (cells without searching
// points are skipped in query()).
void
NeighborhoodSearch::add_to_cell(HashKey const& key, PointID const& id, bool searching)
{
	unsigned int entry_index;
	auto it = m_map.find(key);
	if (it == m_map.end())
	{
		// New cell: append it at the end of m_entries and store its index in the map.
		entry_index = static_cast<unsigned int>(m_entries.size());
		m_entries.emplace_back(key);
		m_map.insert({ key, entry_index });
	}
	else
	{
		entry_index = it->second;
	}
	HashEntry& entry = m_entries[entry_index];
	entry.add(id);
	if (searching)
		entry.n_searching_points++;
}

// Removes point 'id' from the cell with the given key (the cell must exist and contain
// the point) and updates the counter n_searching_points. Returns the index of the cell in
// m_entries, so that the caller can check whether the cell became empty. Empty cells are
// not removed here; this is done later in erase_empty_entries().
unsigned int
NeighborhoodSearch::remove_from_cell(HashKey const& key, PointID const& id, bool searching)
{
	unsigned int const entry_index = m_map.find(key)->second;
	HashEntry& entry = m_entries[entry_index];
	entry.erase(id);
	if (searching)
		entry.n_searching_points--;
	return entry_index;
}


// Changes the number of points of a point set. Existing points are assumed to keep their
// positions. Points with index >= size are removed from their cells (shrink); new points
// with index >= old size are inserted into their cells (grow).
void
NeighborhoodSearch::resize_point_set(unsigned int index, Real const* x, std::size_t size)
{
	PointSet& point_set = m_point_sets[index];
	std::size_t old_size = point_set.n_points();

	if (!m_initialized)
	{
		throw NeighborhoodSearchNotInitialized{};
	}

	bool const searching = m_activation_table.is_searching_neighbors(index);

	// Shrink: remove the points [size, old_size) from their cells. Their cells are known
	// from m_keys. Cells that become empty are collected and removed afterwards.
	if (old_size > size)
	{
		std::vector<unsigned int> to_delete;
		for (unsigned int i = static_cast<unsigned int>(size); i < old_size; i++)
		{
			unsigned int const entry_index = remove_from_cell(point_set.m_keys[i], { index, i }, searching);
			if (m_erase_empty_cells && m_entries[entry_index].n_indices() == 0)
			{
				to_delete.push_back(entry_index);
			}
		}
		if (m_erase_empty_cells)
		{
			// erase_empty_entries() sorts and checks the list itself, so the order of
			// to_delete does not matter here.
			erase_empty_entries(to_delete);
		}
	}

	point_set.resize(x, size);

	// Grow: compute the cells of the new points [old_size, size) and insert them.
	for (unsigned int i = static_cast<unsigned int>(old_size); i < point_set.n_points(); i++)
	{
		HashKey key = cell_index(point_set.point(i));
		point_set.m_keys[i] = point_set.m_old_keys[i] = key;
		add_to_cell(key, { index, i }, searching);
	}
}

// Recomputes the counter n_searching_points of all cells if the activation table has been
// changed since the last call.
void
NeighborhoodSearch::update_activation_table()
{
	if (m_activation_table != m_old_activation_table)
	{
		for (auto& entry : m_entries)
		{
			auto& n = entry.n_searching_points;
			n = 0u;
			for (auto const& idx : entry.indices)
			{
				if (m_activation_table.is_searching_neighbors(idx.point_set_id))
				{
					++n;
				}
			}
		}
		m_old_activation_table = m_activation_table;
	}
}

void
NeighborhoodSearch::find_neighbors(bool points_changed_)
{
	if (points_changed_)
	{
		update_point_sets();
	}
	update_activation_table();
	query();
}

// Updates the spatial grid after the points have moved:
//  1. compute the new cell of every point of every dynamic point set (parallel),
//  2. move the points which changed their cell (update_hash_table, serial),
//  3. remove cells which became empty (erase_empty_entries, only if enabled).
void
NeighborhoodSearch::update_point_sets()
{
	if (!m_initialized)
	{
		init();
		m_initialized = true;
	}

	// Step 1: compute the cells of all points. The keys of the previous step are kept in
	// m_old_keys (by swapping the arrays), so that update_hash_table() can detect points
	// which changed their cell. The loop runs in parallel over the points (not over the
	// point sets, since there are typically only very few point sets).
	for (PointSet& d : m_point_sets)
	{
		if (!d.is_dynamic())
			continue;
		d.m_keys.swap(d.m_old_keys);
		int const n_points = static_cast<int>(d.n_points());
#pragma omp parallel for schedule(static)
		for (int i = 0; i < n_points; ++i)
		{
			d.m_keys[i] = cell_index(d.point(i));
		}
	}

	// Steps 2 and 3.
	std::vector<unsigned int> to_delete;
	update_hash_table(to_delete);
	if (m_erase_empty_cells)
	{
		erase_empty_entries(to_delete);
	}
}

void
NeighborhoodSearch::find_neighbors(unsigned int point_set_id, unsigned int point_index, std::vector<std::vector<unsigned int>> &neighbors)
{
	query(point_set_id, point_index, neighbors);
}

void
NeighborhoodSearch::find_neighbors(Real const* x, std::vector<std::vector<unsigned int>> &neighbors)
{
	query(x, neighbors);
}

// Removes the empty cells whose indices are listed in to_delete.
//
// Method ("swap and pop"): the order of the cells in m_entries does not matter. Therefore,
// an empty cell is removed by moving the LAST cell of m_entries into its slot and
// shrinking the array by one. Only the map value of the moved cell has to be updated,
// so each removal costs O(1) instead of shifting the array and renumbering the whole map.
//
// Example: m_entries = [A, B(empty), C, D], to_delete = {1}
//          -> erase key of B from the map, move D to index 1, set map[D.key] = 1
//          -> m_entries = [A, D, C]
//
// The list may be unsorted, may contain duplicates and may contain cells which have been
// refilled in the meantime; all of this is handled here.
void
NeighborhoodSearch::erase_empty_entries(std::vector<unsigned int>& to_delete)
{
	if (to_delete.empty())
		return;

	// Process the indices in descending order. Then the cell which is moved from the end
	// is never one that still has to be deleted, since all larger indices have already
	// been processed. Duplicates are removed.
	std::sort(to_delete.begin(), to_delete.end(), std::greater<unsigned int>());
	to_delete.erase(std::unique(to_delete.begin(), to_delete.end()), to_delete.end());

	for (unsigned int index : to_delete)
	{
		// Skip cells which are no longer empty (a point moved into the cell after it had
		// been marked) or which no longer exist.
		if (index >= m_entries.size() || m_entries[index].n_indices() != 0)
			continue;

		m_map.erase(m_entries[index].key);
		unsigned int const last = static_cast<unsigned int>(m_entries.size() - 1);
		if (index != last)
		{
			// Move the last cell into the gap and update its index in the hash map.
			m_entries[index] = std::move(m_entries[last]);
			m_map.find(m_entries[index].key)->second = index;
		}
		m_entries.pop_back();
	}
}

// Moves all points which changed their cell since the last update from their old cell
// (m_old_keys) to their new cell (m_keys). Cells which become empty are appended to
// to_delete (only if empty cells should be erased).
//
// This function is serial, since it modifies the hash map and m_entries. Static point
// sets are skipped: their keys are not recomputed, so they cannot change.
void
NeighborhoodSearch::update_hash_table(std::vector<unsigned int>& to_delete)
{
	for (unsigned int j = 0; j < m_point_sets.size(); ++j)
	{
		PointSet& d = m_point_sets[j];
		if (!d.is_dynamic())
			continue;
		bool const searching = m_activation_table.is_searching_neighbors(j);
		for (unsigned int i = 0; i < d.n_points(); ++i)
		{
			if (d.m_keys[i] == d.m_old_keys[i]) continue;   // point stayed in its cell

			// Insert into the new cell first, then remove from the old one. A cell which
			// becomes empty is only marked here and removed later, so the cell indices
			// stay valid during this loop.
			add_to_cell(d.m_keys[i], { j, i }, searching);
			unsigned int const entry_index = remove_from_cell(d.m_old_keys[i], { j, i }, searching);
			if (m_erase_empty_cells && m_entries[entry_index].n_indices() == 0)
			{
				to_delete.push_back(entry_index);
			}
		}
	}
}

// Fixed-radius neighborhood search for all points of all point sets.
//
// The domain is divided into cubic cells with edge length r (the search radius). Hence,
// all neighbors of a point lie in its own cell or in one of the 26 adjacent cells.
//
// The search uses the "gather" approach: the cells are distributed among the threads and
// for each point a in a cell, the thread tests all points of the 27 surrounding cells
// and appends the hits ONLY to the neighbor list of a. Since every point belongs to
// exactly one cell, every neighbor list is written by exactly one thread, so no locks or
// atomic operations are needed. The price is that each pair (a, b) is tested twice (once
// from the side of a and once from the side of b), which is much cheaper than the
// synchronization that would be needed to write both lists at once.
//
// The function consists of four phases:
//   1. Copy the activation table and the position pointers into flat local arrays.
//   2. Clear all neighbor lists.
//   3. Copy the ids and positions of all points, ordered by cell, into contiguous buffers.
//   4. The actual search.
void
NeighborhoodSearch::query()
{
	unsigned int const n_sets = static_cast<unsigned int>(m_point_sets.size());

	// --- Phase 1: flat lookup tables --------------------------------------------------
	// active[i * n_sets + j] != 0  <=>  point set i searches neighbors in point set j.
	// searching[i] != 0            <=>  point set i searches neighbors in any point set.
	// positions[i]                 =    position array of point set i (3 Reals per point).
	// These are read in the innermost loops; the flat arrays avoid the double indirection
	// of the activation table (vector of vectors) and the scan in is_searching_neighbors().
	std::vector<unsigned char> active(n_sets * n_sets);
	std::vector<unsigned char> searching(n_sets);
	std::vector<Real const*> positions(n_sets);
	for (unsigned int i = 0; i < n_sets; i++)
	{
		for (unsigned int j = 0; j < n_sets; j++)
			active[i * n_sets + j] = m_activation_table.is_active(i, j);
		searching[i] = m_activation_table.is_searching_neighbors(i);
		positions[i] = m_point_sets[i].m_x;
	}

	// --- Phase 2: clear all neighbor lists --------------------------------------------
	// m_neighbors[j][k] of point set i is the list of neighbors of point k of set i in
	// point set j. clear() keeps the allocated memory, so after the first query the
	// reserve() call does not allocate anymore.
	for (unsigned int i = 0; i < n_sets; i++)
	{
		PointSet &d = m_point_sets[i];
		d.m_neighbors.resize(n_sets);
		for (unsigned int j = 0; j < n_sets; j++)
		{
			auto &n = d.m_neighbors[j];
			n.resize(d.n_points());
			bool const act = active[i * n_sets + j] != 0;
			int const n_points = static_cast<int>(n.size());
#pragma omp parallel for schedule(static)
			for (int k = 0; k < n_points; k++)
			{
				n[k].clear();
				if (act)
					n[k].reserve(INITIAL_NUMBER_OF_NEIGHBORS);
			}
		}
	}

	// --- Phase 3: cell-ordered copies of ids and positions ----------------------------
	// The search below tests each point against ~200 candidates. If the candidate
	// positions were read via their point ids, every test would access a different place
	// in the user's position array (scattered memory accesses). Instead, all points are
	// copied once per query into buffers ordered by cell:
	//
	//   m_cell_start[e] ... m_cell_start[e+1]-1 : the slots of the points of cell e
	//   m_cell_ids[s]                           : point id stored in slot s
	//   m_cell_x[3*s], [3*s+1], [3*s+2]         : position of the point in slot s
	//
	// Then all candidates of one cell are consecutive in memory and are read linearly.

	// 3a) Prefix sum over the cell sizes (serial; there are much fewer cells than points).
	//     The largest cell size is needed for the per-thread hit buffer in phase 4.
	int const n_entries = static_cast<int>(m_entries.size());
	m_cell_start.resize(n_entries + 1);
	m_cell_start[0] = 0u;
	unsigned int max_cell_size = 0u;
	for (int e = 0; e < n_entries; e++)
	{
		m_cell_start[e + 1] = m_cell_start[e] + m_entries[e].n_indices();
		max_cell_size = std::max(max_cell_size, m_entries[e].n_indices());
	}
	unsigned int const n_total = m_cell_start[n_entries];
	m_cell_ids.resize(n_total);
#ifdef CNS_AVX2_FLOAT
	// AVX2: structure-of-arrays layout, i.e. all x, then all y, then all z coordinates,
	// so that 8 consecutive candidates can be loaded with one instruction:
	//   m_cell_x[s], m_cell_x[stride + s], m_cell_x[2*stride + s] : position of slot s
	// Each array is padded by 8 entries, since the last iteration of the AVX loop may
	// read up to 7 slots past the end of a cell (the results are masked out).
	std::size_t const stride = static_cast<std::size_t>(n_total) + 8;
	m_cell_x.resize(3 * stride);
#else
	m_cell_x.resize(3 * static_cast<std::size_t>(n_total));
#endif

	// 3b) Fill the buffers (parallel over cells; each cell writes only its own slots).
#pragma omp parallel for schedule(static)
	for (int e = 0; e < n_entries; e++)
	{
		HashEntry const& entry = m_entries[e];
		unsigned int const start = m_cell_start[e];
		for (unsigned int k = 0; k < entry.n_indices(); k++)
		{
			PointID const& id = entry.indices[k];
			Real const* x = positions[id.point_set_id] + 3 * id.point_id;
#ifdef CNS_AVX2_FLOAT
			std::size_t const s = start + k;
			m_cell_x[s] = x[0];
			m_cell_x[stride + s] = x[1];
			m_cell_x[2 * stride + s] = x[2];
#else
			Real* y = &m_cell_x[3 * static_cast<std::size_t>(start + k)];
			y[0] = x[0];
			y[1] = x[1];
			y[2] = x[2];
#endif
			m_cell_ids[start + k] = id;
		}
	}

	// --- Phase 4: the search ----------------------------------------------------------
	Real const r2 = m_r2;
	unsigned int const* cell_start = m_cell_start.data();
	PointID const* cell_ids = m_cell_ids.data();
#ifdef CNS_AVX2_FLOAT
	Real const* cx = m_cell_x.data();
	Real const* cy = cx + stride;
	Real const* cz = cy + stride;
	__m256 const vr2 = _mm256_set1_ps(r2);
	unsigned int const hits_padding = 8;  // the AVX loop writes up to 8 entries past n_hits
#else
	Real const* cell_x = m_cell_x.data();
	unsigned int const hits_padding = 0;
#endif

#pragma omp parallel
	{
		// Per-thread data:
		//   cells: indices of the (at most 27) non-empty cells around the current cell
		//   hits:  slots of the candidates within the search radius (see below)
		std::array<unsigned int, 27> cells;
		std::vector<unsigned int> hits_buffer(max_cell_size + hits_padding);
		unsigned int* hits = hits_buffer.data();

		// Dynamic scheduling, since the number of points per cell varies strongly
		// (e.g. dense interior vs. sparse surface of a fluid).
#pragma omp for schedule(dynamic, 32)
		for (int e = 0; e < n_entries; e++)
		{
			HashEntry const& entry = m_entries[e];

			// Nothing to do if no point in this cell searches for neighbors.
			if (entry.n_searching_points == 0u)
				continue;

			// 4a) Collect the non-empty cells of the 3x3x3 block around this cell
			//     (including the cell itself). The hash map is only read here, which
			//     is safe for concurrent threads.
			HashKey const& key = entry.key;
			unsigned int n_cells = 0;
			for (int dj = -1; dj <= 1; dj++)
			for (int dk = -1; dk <= 1; dk++)
			for (int dl = -1; dl <= 1; dl++)
			{
				if (dj == 0 && dk == 0 && dl == 0)
				{
					cells[n_cells++] = static_cast<unsigned int>(e);
					continue;
				}
				auto it = m_map.find({ key.k[0] + dj, key.k[1] + dk, key.k[2] + dl });
				if (it != m_map.end() && !m_entries[it->second].indices.empty())
					cells[n_cells++] = it->second;
			}

			// 4b) For every point a of this cell, test all points b of the collected cells.
			for (unsigned int a = cell_start[e]; a < cell_start[e + 1]; a++)
			{
				PointID const va = cell_ids[a];
				unsigned int const sa = va.point_set_id;
				if (!searching[sa])
					continue;

				unsigned char const* act = &active[sa * n_sets];  // row of a's point set
#ifdef CNS_AVX2_FLOAT
				// position of a, broadcast to all 8 lanes
				__m256 const ax = _mm256_set1_ps(cx[a]);
				__m256 const ay = _mm256_set1_ps(cy[a]);
				__m256 const az = _mm256_set1_ps(cz[a]);
#else
				Real const xa0 = cell_x[3 * a], xa1 = cell_x[3 * a + 1], xa2 = cell_x[3 * a + 2];
#endif
				auto& neighbors = m_point_sets[sa].m_neighbors;     // lists of a's point set

				for (unsigned int c = 0; c < n_cells; c++)
				{
					// 4c) Distance tests without data-dependent branches.
					//     Only ~15% of the candidates are neighbors, so a plain
					//     "if (l2 < r2)" would be mispredicted by the CPU very often.
					//     Instead, the slot of every candidate is written to hits[n_hits]
					//     and n_hits is advanced by the result of the comparison (0 or 1).
					//     Non-neighbors are simply overwritten by the next candidate.
					//     After the loop, hits[0 .. n_hits-1] holds exactly the candidates
					//     within the search radius, in their original order.
					//     (hits needs at most max_cell_size entries: after k iterations,
					//     at most k slots have been written.)
					unsigned int const b_begin = cell_start[cells[c]];
					unsigned int const b_end = cell_start[cells[c] + 1];
					unsigned int n_hits = 0;
#ifdef CNS_AVX2_FLOAT
					// AVX2 version of the same idea, 8 candidates per iteration:
					//   - compute the 8 squared distances and compare them with r2,
					//   - movemask turns the 8 comparison results into an 8-bit mask m,
					//   - lanes past the end of the cell are cleared from m,
					//   - for each half of m (4 bits), compress_lut gives the positions
					//     of the hits; b + these positions are stored at hits[n_hits]
					//     and n_hits is advanced by the number of set bits.
					// The products and sums are computed as in the scalar loop (no FMA),
					// so both versions find exactly the same neighbors.
					for (unsigned int b = b_begin; b < b_end; b += 8)
					{
						__m256 const dx = _mm256_sub_ps(ax, _mm256_loadu_ps(cx + b));
						__m256 const dy = _mm256_sub_ps(ay, _mm256_loadu_ps(cy + b));
						__m256 const dz = _mm256_sub_ps(az, _mm256_loadu_ps(cz + b));
						__m256 l2 = _mm256_mul_ps(dx, dx);
						l2 = _mm256_add_ps(l2, _mm256_mul_ps(dy, dy));
						l2 = _mm256_add_ps(l2, _mm256_mul_ps(dz, dz));
						int m = _mm256_movemask_ps(_mm256_cmp_ps(l2, vr2, _CMP_LT_OQ));
						unsigned int const rest = b_end - b;
						if (rest < 8)
							m &= (1 << rest) - 1;

						int const lo = m & 15, hi = m >> 4;
						__m128i idx = _mm_add_epi32(_mm_set1_epi32(static_cast<int>(b)),
							_mm_load_si128(reinterpret_cast<__m128i const*>(compress_lut[lo])));
						_mm_storeu_si128(reinterpret_cast<__m128i*>(hits + n_hits), idx);
						n_hits += static_cast<unsigned int>(_mm_popcnt_u32(static_cast<unsigned int>(lo)));

						idx = _mm_add_epi32(_mm_set1_epi32(static_cast<int>(b + 4)),
							_mm_load_si128(reinterpret_cast<__m128i const*>(compress_lut[hi])));
						_mm_storeu_si128(reinterpret_cast<__m128i*>(hits + n_hits), idx);
						n_hits += static_cast<unsigned int>(_mm_popcnt_u32(static_cast<unsigned int>(hi)));
					}
#else
					for (unsigned int b = b_begin; b < b_end; b++)
					{
						Real const* xb = &cell_x[3 * b];
						Real tmp = xa0 - xb[0];
						Real l2 = tmp * tmp;
						tmp = xa1 - xb[1];
						l2 += tmp * tmp;
						tmp = xa2 - xb[2];
						l2 += tmp * tmp;

						hits[n_hits] = b;
						n_hits += static_cast<unsigned int>(l2 < r2);
					}
#endif

					// 4d) Process the few hits: skip the point itself, check whether
					//     point set sa searches in the point set of b, and append b to
					//     the neighbor list of a. Only this thread writes to a's lists.
					for (unsigned int h = 0; h < n_hits; h++)
					{
						unsigned int const b = hits[h];
						if (b == a)
							continue;
						PointID const vb = cell_ids[b];
						if (act[vb.point_set_id])
							neighbors[vb.point_set_id][va.point_id].push_back(vb.point_id);
					}
				}
			}
		}
	}
}


void
NeighborhoodSearch::query(unsigned int point_set_id, unsigned int point_index, std::vector<std::vector<unsigned int>> &neighbors)
{
	neighbors.resize(m_point_sets.size());
	PointSet &d = m_point_sets[point_set_id];
	for (unsigned int j = 0; j < m_point_sets.size(); j++)
	{
		auto &n = neighbors[j];
		n.clear();
		if (m_activation_table.is_active(point_set_id, j))
			n.reserve(INITIAL_NUMBER_OF_NEIGHBORS);
	}

	Real const* xa = d.point(point_index);
	HashKey hash_key = cell_index(xa);
	auto it = m_map.find(hash_key);
	HashEntry const& entry = m_entries[it->second];

	// Perform neighborhood search.
	for (unsigned int b = 0; b < entry.n_indices(); ++b)
	{
		PointID const& vb = entry.indices[b];
		if ((point_set_id != vb.point_set_id) || (point_index != vb.point_id))
		{
			if (!m_activation_table.is_active(point_set_id, vb.point_set_id))
			{
				continue;
			}

			PointSet& db = m_point_sets[vb.point_set_id];
			Real const* xb = db.point(vb.point_id);
			Real tmp = xa[0] - xb[0];
			Real l2 = tmp * tmp;
			tmp = xa[1] - xb[1];
			l2 += tmp * tmp;
			tmp = xa[2] - xb[2];
			l2 += tmp * tmp;

			if (l2 < m_r2)
			{
				neighbors[vb.point_set_id].push_back(vb.point_id);
			}
		}
	}

	for (int dj = -1; dj <= 1; dj++)
	{
		for (int dk = -1; dk <= 1; dk++)
		{
			for (int dl = -1; dl <= 1; dl++)
			{
				int l_ind = 9 * (dj + 1) + 3 * (dk + 1) + (dl + 1);
				if (l_ind == 13)
				{
					continue;
				}

				auto it = m_map.find({ hash_key.k[0] + dj, hash_key.k[1] + dk, hash_key.k[2] + dl });
				if (it == m_map.end())
					continue;

				HashEntry const& entry_ = m_entries[it->second];
				unsigned int n_ind = entry_.n_indices();
				for (unsigned int j = 0; j < n_ind; ++j)
				{
					PointID const& vb = entry_.indices[j];
					if (!m_activation_table.is_active(point_set_id, vb.point_set_id))
					{
						continue;
					}
					PointSet& db = m_point_sets[vb.point_set_id];

					Real const* xb = db.point(vb.point_id);
					Real tmp = xa[0] - xb[0];
					Real l2 = tmp * tmp;
					tmp = xa[1] - xb[1];
					l2 += tmp * tmp;
					tmp = xa[2] - xb[2];
					l2 += tmp * tmp;

					if (l2 < m_r2)
					{
						neighbors[vb.point_set_id].push_back(vb.point_id);
					}
				}
			}
		}
	}
}

void
NeighborhoodSearch::query(Real const* xa, std::vector<std::vector<unsigned int>> &neighbors)
{
	neighbors.resize(m_point_sets.size());
	for (unsigned int j = 0; j < m_point_sets.size(); j++)
	{
		auto &n = neighbors[j];
		n.clear();
		n.reserve(INITIAL_NUMBER_OF_NEIGHBORS);
	}

	HashKey hash_key = cell_index(xa);
	auto it = m_map.find(hash_key);
	if (it != m_map.end())
	{
		HashEntry const& entry = m_entries[it->second];

		// Perform neighborhood search.
		for (unsigned int b = 0; b < entry.n_indices(); ++b)
		{
			PointID const& vb = entry.indices[b];
			PointSet& db = m_point_sets[vb.point_set_id];
			Real const* xb = db.point(vb.point_id);
			Real tmp = xa[0] - xb[0];
			Real l2 = tmp * tmp;
			tmp = xa[1] - xb[1];
			l2 += tmp * tmp;
			tmp = xa[2] - xb[2];
			l2 += tmp * tmp;

			if (l2 < m_r2)
			{
				neighbors[vb.point_set_id].push_back(vb.point_id);
			}
		}
	}

	for (int dj = -1; dj <= 1; dj++)
	{
		for (int dk = -1; dk <= 1; dk++)
		{
			for (int dl = -1; dl <= 1; dl++)
			{
				int l_ind = 9 * (dj + 1) + 3 * (dk + 1) + (dl + 1);
				if (l_ind == 13)
				{
					continue;
				}

				auto it = m_map.find({ hash_key.k[0] + dj, hash_key.k[1] + dk, hash_key.k[2] + dl });
				if (it == m_map.end())
					continue;

				HashEntry const& entry_ = m_entries[it->second];
				unsigned int n_ind = entry_.n_indices();
				for (unsigned int j = 0; j < n_ind; ++j)
				{
					PointID const& vb = entry_.indices[j];
					PointSet& db = m_point_sets[vb.point_set_id];

					Real const* xb = db.point(vb.point_id);
					Real tmp = xa[0] - xb[0];
					Real l2 = tmp * tmp;
					tmp = xa[1] - xb[1];
					l2 += tmp * tmp;
					tmp = xa[2] - xb[2];
					l2 += tmp * tmp;

					if (l2 < m_r2)
					{
						neighbors[vb.point_set_id].push_back(vb.point_id);
					}
				}
			}
		}
	}
}


}

