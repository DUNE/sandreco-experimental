sandreco_add_test_process(sand_test_true_track_filler_test)

target_sources(sand_test_true_track_filler_test PRIVATE test_true_track_filler.cpp)

# ROOT::MathCore for the ROOT Math headers pulled in by common/sand.h
target_link_libraries(sand_test_true_track_filler_test PRIVATE ROOT::MathCore sand_edep_reader)
