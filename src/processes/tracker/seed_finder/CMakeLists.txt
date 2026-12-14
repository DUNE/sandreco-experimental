sandreco_add_process(sand_tracker_seed_finder)

# seed_pipeline.cpp holds the seed building of the module as a function (seeding::build_seeds()), also used by the
# reseeding of sand::tracker::tracker_track_finder, which links this library
target_sources(sand_tracker_seed_finder PRIVATE seed_finder.cpp seeding.cpp seed_pipeline.cpp)

target_link_libraries(sand_tracker_seed_finder PUBLIC sand_tracker_kalman sand_tracker_kalman_engine sand_geoinfo)
