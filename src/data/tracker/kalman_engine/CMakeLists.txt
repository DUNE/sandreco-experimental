# sand_tracker_kalman_engine, the fit of the tracks, offered by the global sand::tracker::kalman::engine (rule 12 of
# docs/tracker/architecture.md). ufw loads the library by the class name of the global. Three parts, one target:
#  - kalman/, headers reachable as <kalman_engine/kalman/...>, namespace sand::tracker::kalman: the smoother, the
#    deterministic annealing filter on a kalman::track, and session, on top of the formulas of
#    sand_tracker_tracker_kalman;
#  - kalman_bridge/, the bridge between the tracker types and the fit, headers reachable as
#    <kalman_engine/kalman_bridge/...>: the conversion of a Kalman track to a sand::tracker::track and the one copy of
#    a stored state (track_conversion.hpp), the summary of a fit for one hypothesis (hypothesis_summary.hpp), the
#    wires of sand::geoinfo and located_hit (kalman_wire.hpp);
#  - the global itself, <kalman_engine/engine.hpp>, configured once in "globals", which makes the sessions with the
#    field of sand::geoinfo, the material of sand::tracker::tracker_material and the constants of
#    sand::tracker::tracker_calibration.
# Installed headers (rule 11): the global and what its users need. The smoother (kalman/smoother.hpp), used by the
# annealing filter only, is not installed; the tests reach it in the build tree.

set(CORE_HDRS kalman/track.hpp kalman/daf.hpp kalman/session.hpp)
set(BRIDGE_HDRS kalman_bridge/track_conversion.hpp kalman_bridge/hypothesis_summary.hpp
                kalman_bridge/kalman_wire.hpp)

sandreco_add_complex_data(sand_tracker_kalman_engine EXPORT_HEADERS engine.hpp ${CORE_HDRS} ${BRIDGE_HDRS})

target_sources(sand_tracker_kalman_engine
               PRIVATE kalman/smoother.hpp engine.cpp kalman/smoother.cpp kalman/daf.cpp kalman/session.cpp
                       kalman_bridge/track_conversion.cpp kalman_bridge/hypothesis_summary.cpp
                       kalman_bridge/kalman_wire.cpp)

target_link_libraries(sand_tracker_kalman_engine PUBLIC sand_tracker_tracker_kalman sand_magnetic_field sand_material
                                                        sand_geoinfo sand_particle_table
                                                        sand_tracker_tracker_calibration sand_tracker_tracker_material)
