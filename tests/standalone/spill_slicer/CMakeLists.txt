include(${CMAKE_SOURCE_DIR}/tools/cmake/standalone_test.cmake)

# The algorithm of the tracker spill slicer and the adapter for its consumers: header-only
add_executable(tracker_time_windows tracker_time_windows.test.cpp)
add_test_with_libs(tracker_time_windows ROOT::Core ROOT::GenVector)

# The configuration of the module: links the process library
add_executable(tracker_spill_slicer_config tracker_spill_slicer_config.test.cpp)
add_test_with_libs(tracker_spill_slicer_config sand_tracker_spill_slicer ROOT::Core ROOT::GenVector)
