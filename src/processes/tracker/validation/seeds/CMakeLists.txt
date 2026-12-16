sandreco_add_process(sand_tracker_seed_validation)

target_sources(sand_tracker_seed_validation PRIVATE seed_validation.cpp)

# The definitions of validation_metrics.hpp are compiled once, in the library of tracker_validation
# The engine gives the session of kalman::seed_quality(), recomputed to count the seeds whose quality fails; the seeding
# library the tolerance under which two wires are in the same view
target_link_libraries(sand_tracker_seed_validation PRIVATE sand_tracker_tracker_validation sand_edep_reader sand_geoinfo
                                                           sand_particle_table sand_root_tgeomanager
                                                           sand_tracker_mc_truth sand_tracker_kalman
                                                           sand_tracker_kalman_engine sand_tracker_seeding ROOT::Hist
                                                           ROOT::Tree ROOT::RIO ROOT::Geom)
