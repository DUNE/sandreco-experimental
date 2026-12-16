# sand_tracker_seeding: the seed building of the tracker, as the global complex data object
# sand::tracker::seeding::seed_builder, used by the module sand::tracker::seed_finder and by the reseeding of
# sand::tracker::tracker_track_finder. Headers reachable as <seeding/...>:
#  - seeding_utilities.hpp: the steps on plain inputs (groups, station points, triplets, time fit), tested on
#    constructed wires;
#  - triplet_seeding.hpp: the settings, the stations of the geometry in z order and build_seeds(), the chaining of the
#    steps on the hits of one time window;
#  - seed_builder.hpp: the global, configured once in "globals", with the settings and the station layout.
# settings_check.cpp holds the check() of the settings structures of seeding_utilities.hpp and triplet_seeding.hpp.

sandreco_add_complex_data(sand_tracker_seeding EXPORT_HEADERS seeding_utilities.hpp triplet_seeding.hpp
                          seed_builder.hpp)

target_sources(sand_tracker_seeding PRIVATE seeding_utilities.cpp triplet_seeding.cpp seed_builder.cpp
                                            settings_check.cpp)

target_link_libraries(sand_tracker_seeding PUBLIC sand_tracker_kalman sand_tracker_kalman_engine sand_geoinfo)
