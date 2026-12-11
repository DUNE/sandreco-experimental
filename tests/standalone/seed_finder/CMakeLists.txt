include(${CMAKE_SOURCE_DIR}/tools/cmake/standalone_test.cmake)

# The algorithm of the seed finder on constructed wires: the functions of seeding.hpp, in the module library
add_executable(tracker_seed_finder tracker_seed_finder.test.cpp)
add_test_with_libs(tracker_seed_finder sand_tracker_seed_finder sand_tracker_kalman)

# The configuration of the module
add_executable(tracker_seed_finder_config tracker_seed_finder_config.test.cpp)
add_test_with_libs(tracker_seed_finder_config sand_tracker_seed_finder sand_geoinfo)
