# sand_tracker_finding: the track finding of the tracker on the hits of one time window, used by the module
# sand::tracker::tracker_track_finder. Headers reachable as <finding/...>, namespace sand::tracker::finding, by role:
#  - finding.hpp: the common part, the iterations over the seeds of a window (order of the seeds, used hits, judging,
#    pruning and refit, reseeding), find_tracks() and its settings finder_config;
#  - road_daf.hpp: the algorithm-specific step "road_daf", the road around a seed fitted with the DAF, and its settings
#    road_config.
# Each file checks the settings structure it defines (check()), with the helpers of common/utils/settings_checks.h.

sandreco_add_complex_data(sand_tracker_finding EXPORT_HEADERS finding.hpp road_daf.hpp)

target_sources(sand_tracker_finding PRIVATE finding.cpp road_daf.cpp)

# road_daf() starts from the seed state of the seed library (to_kalman_state()) and walks the planes of sand_geoinfo
target_link_libraries(sand_tracker_finding PUBLIC sand_tracker_kalman sand_tracker_kalman_bridge sand_tracker_seeding
                                                  sand_geoinfo
                                           PRIVATE sand_tracker_time_windows)
