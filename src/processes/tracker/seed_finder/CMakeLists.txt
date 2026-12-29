sandreco_add_process(sand_tracker_seed_finder)

# The process, seed_finder.cpp, and its parts, one file each:
#  - time_overlap.hpp: whether the time intervals of some hits overlap;
#  - space_points.hpp: the points where the wires of the views of a station cross;
#  - point_triplets.hpp: three points joined by a straight line;
#  - time_fit.hpp: the time of a track from the signals of its wires.
target_sources(sand_tracker_seed_finder PRIVATE seed_finder.cpp space_points.cpp point_triplets.cpp time_fit.cpp)

target_link_libraries(
  sand_tracker_seed_finder PUBLIC sand_tracker_kalman_engine sand_tracker_tracker_calibration
                                  sand_tracker_tracker_kalman sand_geoinfo sand_particle_table)
