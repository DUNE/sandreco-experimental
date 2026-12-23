include(${CMAKE_SOURCE_DIR}/tools/cmake/standalone_test.cmake)

# The track finding on constructed wires and planes, without the module: the checks of its settings, the functions of
# finding.hpp and road_daf.hpp. They are code of the module sand::tracker::tracker_track_finder (rule 1 of
# docs/tracker/architecture.md): the test links the library of the module and includes the headers from its folder.
add_executable(tracker_finding tracker_finding.test.cpp)
target_include_directories(tracker_finding PRIVATE ${CMAKE_SOURCE_DIR}/src/processes/tracker/track_finder)
add_test_with_libs(tracker_finding sand_tracker_tracker_track_finder sand_tracker_kalman_engine)
