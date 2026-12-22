# sand_tracker_seeding: the seed building of the tracker, as the global complex data object
# sand::tracker::seeding::seed_builder, used by the module sand::tracker::seed_finder and by the reseeding of
# sand::tracker::tracker_track_finder. Headers reachable as <seeding/...>, by role:
#  - seeding_utilities.hpp (sand::tracker::seeding): the parts common to any seeder: the hits, groups of adjacent wires,
#    station points, bending frame, time window and the time fit;
#  - triplet_seeding.hpp (sand::tracker::seeding::triplets): the triplet seeder: triplets of station points, its
#    settings and build_triplet_seeds(), the chaining of the steps on the hits of one time window;
#  - seed_builder.hpp: the global, configured once in "globals", with the settings;
#  - seed_fit_interface.hpp (sand::tracker::seeding): the seed as the Kalman fit takes it, to_kalman_state(),
#    set_seed_state() and seed_quality(), used by every seeder, the track finding and the validation.
# A further seeder goes in its own pair of files and namespace, as the triplets. Each file holds the check() of its
# settings structures, with the shared helpers of sand::tracker::seeding::detail (seeding_utilities.hpp).

sandreco_add_complex_data(sand_tracker_seeding EXPORT_HEADERS seeding_utilities.hpp triplet_seeding.hpp
                          seed_builder.hpp seed_fit_interface.hpp)

target_sources(sand_tracker_seeding PRIVATE seeding_utilities.cpp triplet_seeding.cpp seed_builder.cpp
                                            seed_fit_interface.cpp)

target_link_libraries(sand_tracker_seeding PUBLIC sand_tracker_kalman sand_tracker_kalman_bridge sand_geoinfo
                                           PRIVATE sand_tracker_time_windows)
