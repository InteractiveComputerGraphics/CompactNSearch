

add_definitions(-D_USE_MATH_DEFINES)

include_directories("../include")

add_executable(Demo
    main.cpp
)

target_link_libraries(Demo CompactNSearch)

add_executable(test_parity
    test_parity.cpp
)

target_link_libraries(test_parity CompactNSearch)
add_test(NAME test_parity COMMAND test_parity)
