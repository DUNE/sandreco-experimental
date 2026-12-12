sandreco_add_process(sand_tracker_tracker_track_finder)

# finding.cpp: the common part (seed order, used hits, acceptance, iterations); road_daf.cpp: the algorithm "road_daf"
target_sources(sand_tracker_tracker_track_finder PRIVATE tracker_track_finder.cpp finding.cpp road_daf.cpp)

# The reseeding calls seeding::build_seeds(), the code of the seed finder, compiled in its library
target_link_libraries(sand_tracker_tracker_track_finder PUBLIC sand_tracker_kalman sand_tracker_kalman_engine
                                                               sand_tracker_seed_finder
                                                        PRIVATE sand_geoinfo sand_particle_table)
