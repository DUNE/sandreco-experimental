sandreco_add_process(sand_tracker_tracker_ideal_tracks)

target_sources(sand_tracker_tracker_ideal_tracks PRIVATE tracker_ideal_tracks.cpp)

target_link_libraries(sand_tracker_tracker_ideal_tracks PRIVATE sand_edep_reader sand_geoinfo sand_particle_table
                                                                sand_root_tgeomanager sand_tracker_kalman_engine
                                                                sand_tracker_kalman_bridge
                                                                sand_tracker_mc_truth)
