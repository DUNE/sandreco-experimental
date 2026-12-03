sandreco_add_test_process(sand_test_drift_digi_reference_check)
target_sources(sand_test_drift_digi_reference_check PRIVATE drift_digi_reference_check.cpp)

# For the ROOT Math headers pulled in by common/sand.h
target_link_libraries(sand_test_drift_digi_reference_check PRIVATE ROOT::MathCore)
