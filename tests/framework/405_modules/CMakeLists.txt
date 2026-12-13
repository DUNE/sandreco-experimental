sandreco_add_test_process(sand_test_tracker_hits_read_check)

target_sources(sand_test_tracker_hits_read_check PRIVATE tracker_hits_read_check.cpp)

# The text form of hits and tracks, shared with the write check
target_include_directories(sand_test_tracker_hits_read_check PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../404_modules")

target_link_libraries(sand_test_tracker_hits_read_check PRIVATE sand_geoinfo sand_particle_table
                                                                sand_tracker_kalman_engine)
