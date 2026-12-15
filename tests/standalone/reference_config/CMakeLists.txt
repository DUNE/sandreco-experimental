include(${CMAKE_SOURCE_DIR}/tools/cmake/standalone_test.cmake)

# The reference configurations of the tracker chain (config/tracker): their form, and that each one has exactly the
# keys its module or global reads. Links every module of the chain; the validation modules link the Monte Carlo truth,
# which tests may use.
add_executable(tracker_reference_configurations tracker_reference_configurations.test.cpp)
target_include_directories(
  tracker_reference_configurations PRIVATE ${CMAKE_SOURCE_DIR}/src/processes/tracker/validation
                                           ${CMAKE_SOURCE_DIR}/src/processes/tracker/validation/seeds)
add_test_with_libs(
  tracker_reference_configurations
  sand_tracker_spill_slicer
  sand_tracker_seeding
  sand_tracker_seed_finder
  sand_tracker_tracker_track_finder
  sand_tracker_tracker_ideal_tracks
  sand_tracker_tracker_validation
  sand_tracker_seed_validation
  sand_tracker_mc_truth
  sand_geoinfo
  sand_root_tgeomanager
  ROOT::Core
  ROOT::GenVector)
