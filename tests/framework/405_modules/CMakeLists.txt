sandreco_add_test_process(sand_test_tracker_hits_read_check)

target_sources(sand_test_tracker_hits_read_check PRIVATE tracker_hits_read_check.cpp)

# The text form of hits and tracks, shared with the write check
target_include_directories(sand_test_tracker_hits_read_check PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../404_modules")

# The tracker types use the ROOT vectors of include/common/sand.h
target_link_libraries(sand_test_tracker_hits_read_check PRIVATE ROOT::GenVector)
