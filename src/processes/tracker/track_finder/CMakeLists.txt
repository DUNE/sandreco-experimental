sandreco_add_process(sand_tracker_tracker_track_finder)

# finding.cpp: the common part (seed order, used hits, acceptance, iterations); road_daf.cpp: the algorithm "road_daf";
# settings_check.cpp: the checks of their settings
target_sources(sand_tracker_tracker_track_finder PRIVATE tracker_track_finder.cpp finding.cpp road_daf.cpp
                                                         settings_check.cpp)

# The reseeding calls the global sand::tracker::seeding::seed_builder, the seed building of the seed finder
target_link_libraries(sand_tracker_tracker_track_finder PUBLIC sand_tracker_kalman sand_tracker_kalman_engine
                                                               sand_tracker_kalman_bridge sand_tracker_seeding
                                                        PRIVATE sand_geoinfo sand_particle_table)
