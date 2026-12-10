include(${CMAKE_SOURCE_DIR}/tools/cmake/standalone_test.cmake)

add_executable(tracker_time_windows tracker_time_windows.test.cpp)
add_test_with_libs(tracker_time_windows ROOT::Core ROOT::GenVector)
