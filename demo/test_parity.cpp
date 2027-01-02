#include <CompactNSearch>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <iostream>
#include <limits>
#include <random>
#include <string>
#include <vector>

using namespace CompactNSearch;

namespace
{
constexpr double PI = 3.14159265358979323846;

Real sqdist_nofma(std::array<Real, 3> const& a, std::array<Real, 3> const& b)
{
	Real const dx = a[0] - b[0];
	Real const dy = a[1] - b[1];
	Real const dz = a[2] - b[2];
	Real l2 = dx * dx;
	l2 += dy * dy;
	l2 += dz * dz;
	return l2;
}

bool verify_against_bruteforce(
	NeighborhoodSearch const& ns,
	std::vector<std::vector<std::array<Real, 3>>> const& sets,
	Real radius,
	std::string const& label)
{
	Real const r2 = radius * radius;
	unsigned int const n_sets = static_cast<unsigned int>(sets.size());
	for (unsigned int sa = 0; sa < n_sets; ++sa)
	{
		PointSet const& ps = ns.point_set(sa);
		if (ps.n_points() != sets[sa].size())
		{
			std::cerr << "FAIL [" << label << "]: point count mismatch for set " << sa << "\n";
			return false;
		}
		for (unsigned int sb = 0; sb < n_sets; ++sb)
		{
			bool const active = ns.is_active(sa, sb);
			for (unsigned int i = 0; i < sets[sa].size(); ++i)
			{
				std::vector<unsigned int> expected;
				if (active)
				{
					for (unsigned int j = 0; j < sets[sb].size(); ++j)
					{
						if (sa == sb && i == j)
							continue;
						if (sqdist_nofma(sets[sa][i], sets[sb][j]) < r2)
							expected.push_back(j);
					}
				}
				std::vector<unsigned int> got = ps.neighbor_list(sb, i);
				std::sort(got.begin(), got.end());
				if (got != expected)
				{
					std::cerr << "FAIL [" << label << "]: set " << sa << "->" << sb
					          << " pt " << i << " expected " << expected.size()
					          << " got " << got.size() << "\n";
					return false;
				}
			}
		}
	}
	return true;
}

bool test_empty_and_small_remainders()
{
	// Empty point set
	{
		std::vector<std::array<Real, 3>> empty;
		NeighborhoodSearch ns(static_cast<Real>(0.5), true);
		ns.add_point_set(nullptr, 0);
		ns.find_neighbors();
		if (ns.point_set(0).n_points() != 0)
			return false;
	}

	// Sizes 1..33 across dense single cell and multi-cell neighborhoods
	// (covers every 4-lane and 8-lane SIMD remainder and both cell-pack and unpacked paths)
	std::mt19937 rng(101u);
	std::uniform_real_distribution<double> dist(-0.4, 0.4);
	Real const r = static_cast<Real>(0.25);
	for (unsigned int n = 1; n <= 33; ++n)
	{
		std::vector<std::array<Real, 3>> pts(n);
		for (unsigned int i = 0; i < n; ++i)
			pts[i] = {{static_cast<Real>(dist(rng)), static_cast<Real>(dist(rng)), static_cast<Real>(dist(rng))}};
		NeighborhoodSearch ns(r, true);
		ns.add_point_set(pts.data()->data(), pts.size());
		ns.find_neighbors();
		if (!verify_against_bruteforce(ns, {pts}, r, "size_" + std::to_string(n)))
			return false;
	}
	return true;
}

bool test_exact_boundaries()
{
	Real const r = static_cast<Real>(0.5);
	std::vector<std::array<Real, 3>> pts = {
		{{0, 0, 0}},
		{{r, 0, 0}},                                         // l2 == r2 -> NOT neighbor
		{{std::nextafter(r, static_cast<Real>(0)), 0, 0}},   // l2 < r2  -> neighbor
		{{-r, 0, 0}},                                        // l2 == r2 -> NOT neighbor
		{{-std::nextafter(r, static_cast<Real>(0)), 0, 0}},  // l2 < r2  -> neighbor
		{{0, r, 0}},
		{{0, std::nextafter(r, static_cast<Real>(0)), 0}},
		{{0, 0, r}},
		{{0, 0, std::nextafter(r, static_cast<Real>(0))}},
		{{0, 0, 0}},                                         // coincident point -> neighbor
		{{static_cast<Real>(0.1), static_cast<Real>(-0.1), static_cast<Real>(0.1)}},
		{{static_cast<Real>(-0.2), static_cast<Real>(0.2), static_cast<Real>(-0.2)}},
		{{static_cast<Real>(0.6), static_cast<Real>(0.0), static_cast<Real>(0.0)}},
		{{static_cast<Real>(0.61), static_cast<Real>(0.0), static_cast<Real>(0.0)}},
		{{static_cast<Real>(0.62), static_cast<Real>(0.0), static_cast<Real>(0.0)}},
		{{static_cast<Real>(0.63), static_cast<Real>(0.0), static_cast<Real>(0.0)}},
		{{static_cast<Real>(0.64), static_cast<Real>(0.0), static_cast<Real>(0.0)}}
	};

	NeighborhoodSearch ns(r, true);
	ns.add_point_set(pts.data()->data(), pts.size());
	ns.find_neighbors();

	if (!verify_against_bruteforce(ns, {pts}, r, "exact_boundaries"))
		return false;
	PointSet const& ps = ns.point_set(0);
	std::vector<unsigned int> got0 = ps.neighbor_list(0, 0);
	std::sort(got0.begin(), got0.end());
	std::vector<unsigned int> expected0 = {2, 4, 6, 8, 9, 10, 11};
	if (got0 != expected0)
	{
		std::cerr << "FAIL [boundaries]: pt 0 expected 7 neighbors, got " << got0.size() << "\n";
		return false;
	}
	return true;
}

bool test_multi_set_activation_and_pack_paths()
{
	// 4 point sets with asymmetric activation table, exercising both dense packed cells
	// (n_searching_points >= 4) and sparse unpacked cells (n_searching_points < 4).
	std::mt19937 rng(2027u);
	std::uniform_real_distribution<double> dense_d(-0.6, 0.6);
	std::uniform_real_distribution<double> sparse_d(5.0, 15.0);
	Real const r = static_cast<Real>(0.3);

	std::vector<std::vector<std::array<Real, 3>>> sets(4);
	for (unsigned int s = 0; s < 4; ++s)
	{
		sets[s].resize(45);
		for (unsigned int i = 0; i < 35; ++i)
			sets[s][i] = {{static_cast<Real>(dense_d(rng)), static_cast<Real>(dense_d(rng)), static_cast<Real>(dense_d(rng))}};
		for (unsigned int i = 35; i < 45; ++i)
			sets[s][i] = {{static_cast<Real>(sparse_d(rng)), static_cast<Real>(sparse_d(rng)), static_cast<Real>(sparse_d(rng))}};
	}

	NeighborhoodSearch ns(r, true);
	for (unsigned int s = 0; s < 4; ++s)
		ns.add_point_set(sets[s].data()->data(), sets[s].size(), true, true);

	// Asymmetric activation: set 0 searches 0,1,3; set 1 searches 2; set 2 searches none; set 3 searches all
	ns.set_active(0u, 2u, false);
	ns.set_active(1u, 0u, false);
	ns.set_active(1u, 1u, false);
	ns.set_active(1u, 3u, false);
	ns.set_active(2u, false, true);
	ns.find_neighbors();

	if (!verify_against_bruteforce(ns, sets, r, "multi_set_asymmetric"))
		return false;

	// Flip activation table dynamically and re-query without point motion
	ns.set_active(true);
	ns.set_active(3u, 3u, false);
	ns.find_neighbors(false);
	return verify_against_bruteforce(ns, sets, r, "multi_set_flipped");
}

bool test_zsort_resize_and_single_queries()
{
	std::mt19937 rng(777u);
	std::uniform_real_distribution<double> dist(-1.0, 1.0);
	Real const r = static_cast<Real>(0.35);

	std::vector<std::array<Real, 3>> pts(120);
	for (auto& p : pts)
		p = {{static_cast<Real>(dist(rng)), static_cast<Real>(dist(rng)), static_cast<Real>(dist(rng))}};

	NeighborhoodSearch ns(r, true);
	ns.add_point_set(pts.data()->data(), pts.size());
	ns.find_neighbors();
	if (!verify_against_bruteforce(ns, {pts}, r, "pre_zsort"))
		return false;

	ns.z_sort();
	ns.point_set(0).sort_field(pts.data());
	ns.find_neighbors();
	if (!verify_against_bruteforce(ns, {pts}, r, "post_zsort"))
		return false;

	// Shrink then grow via resize_point_set
	pts.resize(80);
	ns.resize_point_set(0, pts.data()->data(), pts.size());
	ns.find_neighbors();
	if (!verify_against_bruteforce(ns, {pts}, r, "after_shrink"))
		return false;

	pts.resize(150);
	for (std::size_t i = 80; i < pts.size(); ++i)
		pts[i] = {{static_cast<Real>(dist(rng)), static_cast<Real>(dist(rng)), static_cast<Real>(dist(rng))}};
	ns.resize_point_set(0, pts.data()->data(), pts.size());
	ns.find_neighbors();
	if (!verify_against_bruteforce(ns, {pts}, r, "after_grow"))
		return false;

	// Single-point queries
	std::vector<std::vector<unsigned int>> nb_idx, nb_x;
	ns.find_neighbors(0, 17, nb_idx);
	std::vector<unsigned int> got_idx = nb_idx[0];
	std::vector<unsigned int> ref_idx = ns.point_set(0).neighbor_list(0, 17);
	std::sort(got_idx.begin(), got_idx.end());
	std::sort(ref_idx.begin(), ref_idx.end());
	if (got_idx != ref_idx)
	{
		std::cerr << "FAIL [single_query_idx]\n";
		return false;
	}

	std::array<Real, 3> probe = {{static_cast<Real>(0.1), static_cast<Real>(-0.2), static_cast<Real>(0.3)}};
	ns.find_neighbors(probe.data(), nb_x);
	std::vector<unsigned int> exp_x;
	for (unsigned int j = 0; j < pts.size(); ++j)
		if (sqdist_nofma(probe, pts[j]) < r * r)
			exp_x.push_back(j);
	std::sort(nb_x[0].begin(), nb_x[0].end());
	if (nb_x[0] != exp_x)
	{
		std::cerr << "FAIL [single_query_x]\n";
		return false;
	}
	return true;
}

bool test_enright_advection()
{
	std::size_t const N = 10;
	Real const r_omega = static_cast<Real>(0.15);
	Real const r_omega2 = r_omega * r_omega;
	Real const r = static_cast<Real>(2.0) * (static_cast<Real>(2.0) * r_omega / static_cast<Real>(N - 1));

	std::vector<std::array<Real, 3>> pts;
	for (unsigned int i = 0; i < N; ++i)
	for (unsigned int j = 0; j < N; ++j)
	for (unsigned int k = 0; k < N; ++k)
	{
		std::array<Real, 3> x = {{
			r_omega * (static_cast<Real>(2.0) * static_cast<Real>(i) / static_cast<Real>(N - 1) - static_cast<Real>(1.0)),
			r_omega * (static_cast<Real>(2.0) * static_cast<Real>(j) / static_cast<Real>(N - 1) - static_cast<Real>(1.0)),
			r_omega * (static_cast<Real>(2.0) * static_cast<Real>(k) / static_cast<Real>(N - 1) - static_cast<Real>(1.0))}};
		if (x[0] * x[0] + x[1] * x[1] + x[2] * x[2] < r_omega2)
		{
			x[0] += static_cast<Real>(0.35);
			x[1] += static_cast<Real>(0.35);
			x[2] += static_cast<Real>(0.35);
			pts.push_back(x);
		}
	}
	std::mt19937 rng(42u);
	std::shuffle(pts.begin(), pts.end(), rng);

	NeighborhoodSearch ns(r, true);
	ns.add_point_set(pts.data()->data(), pts.size(), true, true);
	ns.add_point_set(pts.data()->data(), pts.size(), true, true);
	ns.find_neighbors();
	if (!verify_against_bruteforce(ns, {pts, pts}, r, "enright_init"))
		return false;

	for (int step = 0; step < 5; ++step)
	{
		for (auto& x : pts)
		{
			Real sx = std::sin(static_cast<Real>(PI) * x[0]);
			Real sy = std::sin(static_cast<Real>(PI) * x[1]);
			Real s2x = std::sin(static_cast<Real>(2.0 * PI) * x[0]);
			Real s2y = std::sin(static_cast<Real>(2.0 * PI) * x[1]);
			Real s2z = std::sin(static_cast<Real>(2.0 * PI) * x[2]);
			x[0] += static_cast<Real>(0.005) * (static_cast<Real>(2.0) * sx * sx * s2y * s2z);
			x[1] += static_cast<Real>(0.005) * (-s2x * sy * sy * s2z);
			x[2] += static_cast<Real>(0.005) * (-s2x * sy * sy * s2z);
		}
		ns.find_neighbors();
		if (!verify_against_bruteforce(ns, {pts, pts}, r, "enright_step_" + std::to_string(step)))
			return false;
	}
	return true;
}
} // namespace

int main()
{
	if (!test_empty_and_small_remainders()) return 1;
	if (!test_exact_boundaries()) return 1;
	if (!test_multi_set_activation_and_pack_paths()) return 1;
	if (!test_zsort_resize_and_single_queries()) return 1;
	if (!test_enright_advection()) return 1;
	std::cout << "ALL PARITY TESTS PASSED\n";
	return 0;
}
