include(${CMAKE_SOURCE_DIR}/tools/cmake/standalone_test.cmake)

# The steps of the seed building on constructed wires, in the library of the global
# sand::tracker::seeding::seed_builder: the parts common to the seeders (seeding/utilities/) and the triplet seeder
# (triplet_seeding.hpp)
add_executable(tracker_seeding_utilities tracker_seeding_utilities.test.cpp)
add_test_with_libs(tracker_seeding_utilities sand_tracker_seeding sand_tracker_kalman_engine)

# The circle of the triplet seeder, triplets::detail::circle_state() (rule 10 of docs/tracker/architecture.md)
add_executable(tracker_triplet_seeding tracker_triplet_seeding.test.cpp)
add_test_with_libs(tracker_triplet_seeding sand_tracker_seeding sand_tracker_kalman_engine)

# The seed as the Kalman fit takes it (seed_fit_interface.hpp): the state conversions and seed_quality(), on
# constructed wires; its overload with the geometry on the test data
add_executable(seed_quality seed_quality.test.cpp)
add_test_with_libs(seed_quality sand_tracker_seeding sand_tracker_kalman_engine sand_geoinfo sand_root_tgeomanager)

# The configuration of the global: needs a context with geoinfo
add_executable(tracker_seed_builder_config tracker_seed_builder_config.test.cpp)
add_test_with_libs(tracker_seed_builder_config sand_tracker_seeding sand_geoinfo sand_root_tgeomanager)

# The construction of the global with a sand::geoinfo without a field: a context of its own
add_executable(tracker_seed_builder_no_field tracker_seed_builder_no_field.test.cpp)
add_test_with_libs(tracker_seed_builder_no_field sand_tracker_seeding sand_geoinfo sand_root_tgeomanager)

# The selection of the triplets through seed_builder::build(), on hits computed from known tracks on the wires of the
# test geometry: needs a context with geoinfo, the engine and the global
add_executable(seed_builder_selection seed_builder_selection.test.cpp)
add_test_with_libs(seed_builder_selection sand_tracker_seeding sand_tracker_kalman_engine sand_geoinfo
                   sand_root_tgeomanager)
