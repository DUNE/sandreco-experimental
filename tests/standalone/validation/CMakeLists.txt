include(${CMAKE_SOURCE_DIR}/tools/cmake/standalone_test.cmake)

# The definitions of the validation of the tracks (module tracker_validation) on constructed cases: no geometry and
# no edep-sim file. The functions are in the module library, as those of truth_filler in its test.
add_executable(tracker_validation tracker_validation.test.cpp)
target_include_directories(tracker_validation PRIVATE ${CMAKE_SOURCE_DIR}/src/processes/tracker/validation)
add_test_with_libs(tracker_validation sand_tracker_tracker_validation sand_tracker_mc_truth sand_tracker_kalman ROOT::RIO
                   ROOT::Tree)
