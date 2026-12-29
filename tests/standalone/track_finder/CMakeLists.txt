include(${CMAKE_SOURCE_DIR}/tools/cmake/standalone_test.cmake)

# The configuration of the module. The track finding of the module has its own tests in tests/standalone/finding
add_executable(track_finder_config track_finder_config.test.cpp)
add_test_with_libs(track_finder_config sand_tracker_track_finder)
