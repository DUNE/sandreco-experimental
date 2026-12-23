include(${CMAKE_SOURCE_DIR}/tools/cmake/standalone_test.cmake)

# The time windows library: the windows of a store, the hits of each window, the time order and the time tests
add_executable(tracker_time_windows tracker_time_windows.test.cpp)
add_test_with_libs(tracker_time_windows sand_tracker_time_windows ROOT::Core ROOT::GenVector)
