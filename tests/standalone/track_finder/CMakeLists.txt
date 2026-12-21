include(${CMAKE_SOURCE_DIR}/tools/cmake/standalone_test.cmake)

# The configuration of the module: configure() gets the global seed_builder. The library sand_tracker_finding has its
# own tests in tests/standalone/finding
add_executable(tracker_track_finder_config tracker_track_finder_config.test.cpp)
add_test_with_libs(tracker_track_finder_config sand_tracker_tracker_track_finder sand_tracker_seeding sand_geoinfo
                   sand_root_tgeomanager)
