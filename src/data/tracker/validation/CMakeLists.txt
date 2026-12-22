# The validation of the tracker chain against the Monte Carlo truth (layer 7 of docs/tracker/architecture.md): for
# validation only, on the allow-list of tests/code_rules/check_mc_truth_boundary.py. No reconstruction component may
# link a target of this folder.
add_subdirectory(mc_truth)

# sand_tracker_validation: the definitions of the validation shared by the validation modules (track validation and
# seed validation), as functions of plain inputs. Headers reachable as <validation/...>, namespace
# sand::tracker::validation.
sandreco_add_complex_data(sand_tracker_validation EXPORT_HEADERS validation_metrics.hpp)

target_sources(sand_tracker_validation PRIVATE validation_metrics.cpp)

# The headers use the types of the Monte Carlo truth (digit_truth, plane_crossing)
target_link_libraries(sand_tracker_validation PUBLIC sand_tracker_mc_truth)
