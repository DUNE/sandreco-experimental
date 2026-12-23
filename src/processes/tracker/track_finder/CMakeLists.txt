# sand_tracker_tracker_track_finder: the module of the track finding on the hits of each time window. Code used by this
# module only (rule 1 of docs/tracker/architecture.md), namespace sand::tracker::finding, by role:
#  - finding.hpp: the common part, the iterations over the seeds of a window (order of the seeds, used hits, judging,
#    pruning and refit, reseeding), find_tracks() and its settings finder_config;
#  - road_daf.hpp: the algorithm-specific step "road_daf", the road around a seed fitted with the DAF, and its settings
#    road_config.
# Each file checks the settings structure it defines (check()), with the helpers of common/utils/settings_checks.h.
# The test tracker_finding links this library and includes the two headers from this folder.
sandreco_add_process(sand_tracker_tracker_track_finder)

target_sources(sand_tracker_tracker_track_finder PRIVATE tracker_track_finder.cpp finding.cpp road_daf.cpp)

# road_daf() starts from the seed state of the seed library (to_kalman_state()) and walks the planes of sand_geoinfo;
# the reseeding calls the global sand::tracker::seeding::seed_builder, the seed building of the seed finder
target_link_libraries(sand_tracker_tracker_track_finder PUBLIC sand_tracker_kalman_engine sand_tracker_seeding
                                                               sand_geoinfo
                                                        PRIVATE sand_particle_table sand_tracker_time_windows)
