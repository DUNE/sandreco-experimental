# sand_tracker_mc_truth: the Monte Carlo truth of the tracker digits and of their charged particles (owner of each
# digit, hits along the motion, true state on each wire plane). Used by the module tracker_ideal_tracks and by the
# validation of the fitted tracks. Headers reachable as <mc_truth/...>. It does not depend on the Kalman library, and
# the Kalman library does not depend on it.

sandreco_add_complex_data(sand_tracker_mc_truth EXPORT_HEADERS mc_truth.hpp)

target_sources(sand_tracker_mc_truth PRIVATE mc_truth.cpp)

target_link_libraries(sand_tracker_mc_truth PUBLIC sand_edep_reader sand_geoinfo sand_particle_table ROOT::Geom)
