include(${CMAKE_SOURCE_DIR}/tools/cmake/standalone_test.cmake)

# The configuration of the module: links the process library
add_executable(tracker_spill_slicer_config tracker_spill_slicer_config.test.cpp)
add_test_with_libs(tracker_spill_slicer_config sand_tracker_spill_slicer ROOT::Core ROOT::GenVector)
