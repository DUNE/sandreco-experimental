sandreco_add_test_process(sand_test_drift_digi_reference_write)
target_sources(sand_test_drift_digi_reference_write PRIVATE drift_digi_reference_write.cpp)

# For the ROOT Math headers pulled in by common/sand.h
target_link_libraries(sand_test_drift_digi_reference_write PRIVATE ROOT::MathCore)
