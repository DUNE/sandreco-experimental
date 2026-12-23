# The validation of the tracker chain against the Monte Carlo truth (layer 7 of docs/tracker/architecture.md): for
# validation only, on the allow-list of tests/code_rules/check_mc_truth_boundary.py. No reconstruction component may
# link a target of this folder.
add_subdirectory(mc_truth)

# sand_tracker_validation: the definitions of the validation shared by the validation modules (track validation and
# seed validation), as functions of plain inputs. Headers reachable as <validation/...>, namespace
# sand::tracker::validation, by role:
#  - association.hpp: track or seed to true particle, classes matched, clone and fake, the reconstructable cut, the
#    truth of a particle common to both validations (particle_info);
#  - comparison.hpp: a fitted state, a seed or a hypothesis against the true state, the side of a wire;
#  - statistics.hpp: core, quantiles and tails of a sample, the JSON summary of a sample;
#  - output_files.hpp: one registry of the output paths of the validation modules, the JSON of a summary, the end of
#    the ROOT file and the report of a failure to write.
sandreco_add_complex_data(sand_tracker_validation EXPORT_HEADERS association.hpp comparison.hpp statistics.hpp
                                                   output_files.hpp)

target_sources(sand_tracker_validation PRIVATE association.cpp comparison.cpp statistics.cpp
                                               output_files.cpp)

# The headers use the types of the Monte Carlo truth (digit_truth, plane_crossing)
target_link_libraries(sand_tracker_validation PUBLIC sand_tracker_mc_truth)
# close_root_file() writes and closes a TFile
target_link_libraries(sand_tracker_validation PRIVATE ROOT::RIO)
