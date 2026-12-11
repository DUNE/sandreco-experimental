sandreco_add_test_process(sand_test_ideal_tracks_check)

target_sources(sand_test_ideal_tracks_check PRIVATE ideal_tracks_check.cpp)

target_link_libraries(sand_test_ideal_tracks_check PRIVATE sand_edep_reader sand_geoinfo sand_particle_table
                                                           sand_root_tgeomanager sand_tracker_kalman_engine
                                                           sand_tracker_mc_truth)
