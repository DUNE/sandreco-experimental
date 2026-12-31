sandreco_add_process(sand_tracker_track_fitter)

# The process (track_fitter.hpp) and the parts of the fit of a track, one file each:
#  - fit_plane.hpp: the hits of a track on a plane, with a weight for each side of their wires;
#  - filter_and_smooth.hpp: one fit, with the weights as they are;
#  - annealing.hpp: the weights, from some fits that follow the hits more and more strictly.
target_sources(sand_tracker_track_fitter PRIVATE track_fitter.cpp filter_and_smooth.cpp annealing.cpp)

target_link_libraries(sand_tracker_track_fitter PUBLIC sand_tracker_kalman_engine sand_tracker_tracker_kalman
                                                       sand_geoinfo sand_particle_table
                                                       sand_tracker_tracker_calibration)
