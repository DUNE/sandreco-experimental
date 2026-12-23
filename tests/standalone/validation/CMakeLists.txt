include(${CMAKE_SOURCE_DIR}/tools/cmake/standalone_test.cmake)

# The library of the validation (sand_tracker_validation_truth_comparison) and its global truth_comparison on
# constructed cases, without the modules: no geometry and no edep-sim file
add_executable(validation_truth_comparison validation_truth_comparison.test.cpp)
add_test_with_libs(validation_truth_comparison sand_tracker_validation_truth_comparison sand_tracker_mc_truth
                                               ROOT::RIO ROOT::Hist)

# The module track_validation without events: its configuration and its files; with the seed validation, for the
# registry of the output paths that the two share; the energy loss of a true particle (energy_loss.hpp of the module)
add_executable(track_validation track_validation.test.cpp)
target_include_directories(
  track_validation PRIVATE ${CMAKE_SOURCE_DIR}/src/processes/tracker/validation/track_validation
                           ${CMAKE_SOURCE_DIR}/src/processes/tracker/validation/seed_validation)
add_test_with_libs(track_validation sand_tracker_track_validation sand_tracker_seed_validation
                                    sand_tracker_validation_truth_comparison sand_tracker_kalman_engine ROOT::RIO
                                    ROOT::Tree)

# The configuration of the module seed_validation: a configuration is accepted, values out of range are rejected
add_executable(tracker_seed_validation_config tracker_seed_validation_config.test.cpp)
target_include_directories(tracker_seed_validation_config
                           PRIVATE ${CMAKE_SOURCE_DIR}/src/processes/tracker/validation/seed_validation)
add_test_with_libs(tracker_seed_validation_config sand_tracker_seed_validation sand_tracker_validation_truth_comparison
                                                  sand_tracker_kalman_engine sand_tracker_mc_truth ROOT::RIO ROOT::Tree)
