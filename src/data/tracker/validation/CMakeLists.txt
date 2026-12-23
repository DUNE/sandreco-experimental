# The validation of the tracker chain against the Monte Carlo truth (layer 7 of docs/tracker/architecture.md): for
# validation only, on the allow-list of tests/code_rules/check_mc_truth_boundary.py. No reconstruction component may
# link a target of this folder.
add_subdirectory(mc_truth)

# sand_tracker_validation_truth_comparison: the comparison with the Monte Carlo truth, offered by the global
# sand::tracker::validation::truth_comparison (rule 12 of docs/tracker/architecture.md) to the validation modules
# (track validation and seed validation). ufw loads the library by the class name of the global. Headers reachable as
# <validation/...>, namespace sand::tracker::validation, by role:
#  - truth_comparison.hpp: the global, configured once in "globals": the least purity of a match (min_purity) and the
#    registry of the output paths of the modules;
#  - association.hpp: track or seed to true particle, classes matched, clone and fake, the reconstructable cut, the
#    truth of a particle common to both validations (particle_info);
#  - comparison.hpp: a fitted state, a seed or a hypothesis against the true state, the side of a wire;
#  - statistics.hpp: core, quantiles and tails of a sample, the JSON summary of a sample;
#  - output_files.hpp: the claims of the output paths in the registry of the global, the JSON of a summary, the end of
#    the ROOT file and the report of a failure to write.
sandreco_add_complex_data(sand_tracker_validation_truth_comparison
                          EXPORT_HEADERS truth_comparison.hpp association.hpp comparison.hpp statistics.hpp
                                         output_files.hpp)

target_sources(sand_tracker_validation_truth_comparison PRIVATE truth_comparison.cpp association.cpp comparison.cpp
                                                                statistics.cpp output_files.cpp)

# The headers use the types of the Monte Carlo truth (digit_truth, plane_crossing)
target_link_libraries(sand_tracker_validation_truth_comparison PUBLIC sand_tracker_mc_truth)
# close_root_file() writes and closes a TFile
target_link_libraries(sand_tracker_validation_truth_comparison PRIVATE ROOT::RIO)
