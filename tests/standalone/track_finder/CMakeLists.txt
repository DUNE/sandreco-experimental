include(${CMAKE_SOURCE_DIR}/tools/cmake/standalone_test.cmake)

# The track finder on constructed wires: the functions of finding.hpp and road_daf.hpp, in the module library
add_executable(tracker_track_finder tracker_track_finder.test.cpp)
add_test_with_libs(tracker_track_finder sand_tracker_tracker_track_finder sand_tracker_kalman)

# The configuration of the module, against its reference configuration: configure() gets the global seed_builder
add_executable(tracker_track_finder_config tracker_track_finder_config.test.cpp)
add_test_with_libs(tracker_track_finder_config sand_tracker_tracker_track_finder sand_tracker_seeding sand_geoinfo
                   sand_root_tgeomanager)
