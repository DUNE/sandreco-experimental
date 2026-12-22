# sand_tracker_kalman_bridge: the bridge between the tracker types and the Kalman library, headers reachable as
# <kalman_bridge/...>, namespace sand::tracker::kalman:
#  - track_conversion.hpp: a Kalman track as a sand::tracker::track (to_tracker_track()), the enums of the stored
#    track, and the one copy of a state into and out of the arrays of a stored state (track site and seed), with the
#    compile-time check of the two layouts;
#  - hypothesis_summary.hpp: the summary of a fit for one mass hypothesis, add_hypothesis_fit();
#  - hypothesis.hpp: the particle hypothesis of a PDG code with sand::particle_table, and is_electron();
#  - kalman_wire.hpp: the wires of sand::geoinfo as Kalman wires, and located_hit, a hit with its wire and its place in
#    the geometry, as the seeding and the track finding use it.
# It holds no global: the fit service, the global sand::tracker::kalman::engine, is sand_tracker_kalman_engine.

sandreco_add_complex_data(sand_tracker_kalman_bridge EXPORT_HEADERS track_conversion.hpp hypothesis_summary.hpp
                          hypothesis.hpp kalman_wire.hpp)

target_sources(sand_tracker_kalman_bridge PRIVATE track_conversion.cpp hypothesis_summary.cpp hypothesis.cpp
                                                  kalman_wire.cpp)

target_link_libraries(sand_tracker_kalman_bridge PUBLIC sand_tracker_kalman sand_geoinfo sand_particle_table)
