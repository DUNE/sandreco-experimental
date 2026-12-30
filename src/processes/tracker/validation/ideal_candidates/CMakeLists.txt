sandreco_add_process(sand_tracker_ideal_candidates)

target_sources(sand_tracker_ideal_candidates PRIVATE ideal_candidates.cpp)

target_link_libraries(sand_tracker_ideal_candidates PRIVATE sand_edep_reader sand_geoinfo sand_particle_table
                                                            sand_root_tgeomanager sand_tracker_mc_truth)
