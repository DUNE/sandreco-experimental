# sand_tracker_seeding: the seed building of the tracker, as the global complex data object
# sand::tracker::seeding::seed_builder, used by the module sand::tracker::seed_finder and by the reseeding of
# sand::tracker::tracker_track_finder. Headers reachable as <seeding/...>, by role:
#  - utilities/ (sand::tracker::seeding): the parts common to any seeder, one file per concept: the groups of adjacent
#    wires (wire_groups.hpp), the station points (station_points.hpp), the bending frame of the field
#    (bending_frame.hpp) and the time fit of a seed (seed_time_fit.hpp);
#  - triplet_seeding.hpp (sand::tracker::seeding::triplets): the triplet seeder: triplets of station points, its
#    settings and build_triplet_seeds(), the chaining of the steps on the hits of one time window;
#  - seed_builder.hpp: the global, configured once in "globals", with the settings;
#  - seed_fit_interface.hpp (sand::tracker::seeding): the seed as the Kalman fit takes it, to_kalman_state(),
#    set_seed_state() and seed_quality(), used by every seeder, the track finding and the validation.
# A further seeder goes in its own pair of files and namespace, as the triplets. Each file holds the check() of its
# settings structures, with the shared checks of common/utils/settings_checks.h.
# Installed headers (rule 11 of docs/tracker/architecture.md): the global and the seed as the fit takes it, what the
# modules use. The seeders and utilities/ are files of the library: seed_builder holds the settings of the seeder behind
# a pointer, so its header does not include them; the tests reach them in the build tree.

sandreco_add_complex_data(sand_tracker_seeding EXPORT_HEADERS seed_builder.hpp seed_fit_interface.hpp)

target_sources(sand_tracker_seeding PRIVATE utilities/wire_groups.hpp utilities/station_points.hpp
                                            utilities/bending_frame.hpp utilities/seed_time_fit.hpp triplet_seeding.hpp
                                            utilities/wire_groups.cpp utilities/station_points.cpp
                                            utilities/bending_frame.cpp utilities/seed_time_fit.cpp
                                            triplet_seeding.cpp seed_builder.cpp seed_fit_interface.cpp)

target_link_libraries(sand_tracker_seeding PUBLIC sand_tracker_kalman_engine sand_geoinfo
                                           PRIVATE sand_tracker_time_windows)
