# sand_tracker_seeding: the seed building of the tracker, as the global complex data object
# sand::tracker::seeding::seed_builder, used by the module sand::tracker::seed_finder and by the reseeding of
# sand::tracker::tracker_track_finder. Headers reachable as <seeding/...>, by role:
#  - seeding_utilities.hpp (sand::tracker::seeding): the parts common to any seeder: the stations of the geometry in z
#    order, the hits, groups of adjacent wires, station points, bending frame, time window and the time fit;
#  - triplet_seeding.hpp (sand::tracker::seeding::triplets): the triplet seeder: triplets of station points, its
#    settings and build_triplet_seeds(), the chaining of the steps on the hits of one time window;
#  - seed_builder.hpp: the global, configured once in "globals", with the settings and the station layout.
# A further seeder goes in its own pair of files and namespace, as the triplets. settings_check.cpp holds the check()
# of the settings structures of both headers.

sandreco_add_complex_data(sand_tracker_seeding EXPORT_HEADERS seeding_utilities.hpp triplet_seeding.hpp
                          seed_builder.hpp)

target_sources(sand_tracker_seeding PRIVATE seeding_utilities.cpp triplet_seeding.cpp seed_builder.cpp
                                            settings_check.cpp)

target_link_libraries(sand_tracker_seeding PUBLIC sand_tracker_kalman sand_tracker_kalman_engine sand_geoinfo)
