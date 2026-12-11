sandreco_add_process(sand_tracker_seed_validation)

target_sources(sand_tracker_seed_validation PRIVATE seed_validation.cpp)

# The definitions of validation_metrics.hpp are compiled once, in the library of tracker_validation
target_link_libraries(sand_tracker_seed_validation PRIVATE sand_tracker_tracker_validation sand_edep_reader sand_geoinfo
                                                           sand_particle_table sand_root_tgeomanager
                                                           sand_tracker_mc_truth ROOT::Hist ROOT::Tree ROOT::RIO
                                                           ROOT::Geom)
