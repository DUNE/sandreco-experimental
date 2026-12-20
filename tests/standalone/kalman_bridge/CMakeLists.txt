include(${CMAKE_SOURCE_DIR}/tools/cmake/standalone_test.cmake)

# The bridge between the tracker types and the Kalman library, on constructed tracks: no geometry, no job
add_executable(track_conversion track_conversion.test.cpp)
add_test_with_libs(track_conversion sand_tracker_kalman_bridge)

add_executable(hypothesis hypothesis.test.cpp)
add_test_with_libs(hypothesis sand_tracker_kalman_bridge)
