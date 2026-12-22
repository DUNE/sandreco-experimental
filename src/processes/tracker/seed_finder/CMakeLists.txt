sandreco_add_process(sand_tracker_seed_finder)

# The seed building is the global sand::tracker::seeding::seed_builder (src/data/tracker/seeding), shared with the
# reseeding of sand::tracker::tracker_track_finder: the module only slices the hits by window and collects the seeds
target_sources(sand_tracker_seed_finder PRIVATE seed_finder.cpp)

target_link_libraries(sand_tracker_seed_finder PUBLIC sand_tracker_seeding
                                               PRIVATE sand_tracker_kalman_engine sand_tracker_time_windows sand_geoinfo)
