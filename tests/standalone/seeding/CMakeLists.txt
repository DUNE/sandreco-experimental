include(${CMAKE_SOURCE_DIR}/tools/cmake/standalone_test.cmake)

# The steps of the seed building on constructed wires: the functions of seeding_utilities.hpp, in the library of the
# global sand::tracker::seeding::seed_builder
add_executable(tracker_seeding_utilities tracker_seeding_utilities.test.cpp)
add_test_with_libs(tracker_seeding_utilities sand_tracker_seeding sand_tracker_kalman)

# The configuration of the global: needs a context with geoinfo
add_executable(tracker_seed_builder_config tracker_seed_builder_config.test.cpp)
add_test_with_libs(tracker_seed_builder_config sand_tracker_seeding sand_geoinfo sand_root_tgeomanager)
