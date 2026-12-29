sandreco_add_process(sand_tracker_seed_finder)

# The process runs the global sand::tracker::seeding::seed_builder. The parts of the new method, one file each, are not
# used by the process yet:
#  - common_time.hpp: whether a set of hits has a common time;
#  - space_points.hpp: the points where the wires of the views of a station cross;
#  - point_triplets.hpp: three points joined by a straight line.
target_sources(sand_tracker_seed_finder PRIVATE seed_finder.cpp space_points.cpp point_triplets.cpp)

target_link_libraries(sand_tracker_seed_finder PUBLIC sand_tracker_seeding sand_tracker_kalman_engine sand_magnetic_field
                                                      sand_geoinfo)
