sandreco_add_process(sand_tracker_seed_validation)

target_sources(sand_tracker_seed_validation PRIVATE seed_validation.cpp seed_validation_summary.cpp
                                                    seed_validation_internal.hpp)

# The definitions of the validation are the library sand_tracker_validation_truth_comparison of the global
# sand::tracker::validation::truth_comparison, shared with the track validation; the header of the module uses them.
target_link_libraries(sand_tracker_seed_validation PUBLIC sand_tracker_validation_truth_comparison)
target_link_libraries(sand_tracker_seed_validation PRIVATE sand_edep_reader sand_geoinfo sand_particle_table
                                                           sand_root_tgeomanager sand_tracker_mc_truth ROOT::Hist
                                                           ROOT::Tree ROOT::RIO ROOT::Geom)
