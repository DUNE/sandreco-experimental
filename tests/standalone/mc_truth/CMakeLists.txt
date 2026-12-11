include(${CMAKE_SOURCE_DIR}/tools/cmake/standalone_test.cmake)

# The truth helper of the tracker on constructed cases: no geometry and no edep-sim file.
add_executable(tracker_mc_truth tracker_mc_truth.test.cpp)
add_test_with_libs(tracker_mc_truth sand_tracker_mc_truth)
