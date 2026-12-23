include(${CMAKE_SOURCE_DIR}/tools/cmake/standalone_test.cmake)

# The configuration of the module tracker_ideal_tracks: a configuration is accepted, values out of range are rejected.
# The module links the Monte Carlo truth, which tests may use.
add_executable(tracker_ideal_tracks_config tracker_ideal_tracks_config.test.cpp)
add_test_with_libs(tracker_ideal_tracks_config sand_tracker_tracker_ideal_tracks sand_tracker_kalman_engine
                                               sand_tracker_mc_truth sand_geoinfo ROOT::Core ROOT::GenVector)
