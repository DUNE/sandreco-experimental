# sand_tracker_kalman_engine, the Kalman library of the tracker, offered by the global sand::tracker::kalman::engine
# (rule 12 of docs/tracker/architecture.md). ufw loads the library by the class name of the global. Three parts, one
# target:
#  - kalman/, the core, headers reachable as <kalman_engine/kalman/...>, namespace sand::tracker::kalman: state,
#    propagator, material, measurement models, update, smoother, deterministic annealing filter on a kalman::track,
#    and session. It takes the field as a sand::magnetic_field, the particle as a particle_hypothesis and the material
#    as a sand::material_probe, and includes neither the geometry nor the tracker types;
#  - kalman_bridge/, the bridge between the tracker types and the core, headers reachable as
#    <kalman_engine/kalman_bridge/...>: the conversion of a Kalman track to a sand::tracker::track and the one copy of
#    a stored state (track_conversion.hpp), the summary of a fit for one hypothesis (hypothesis_summary.hpp), the
#    hypothesis of a PDG code (hypothesis.hpp), the wires of sand::geoinfo and located_hit (kalman_wire.hpp);
#  - the global itself, <kalman_engine/engine.hpp>, configured once in "globals", which makes the sessions with the
#    field of sand::geoinfo and the material of the tracker stations (station_material.hpp, station_material_budget,
#    from sand::geoinfo::tracker_info and sand::material_table).
# Installed headers (rule 11): the global and what its users and the users of the core need. The Kalman filter
# step (kalman/filter.hpp), used by the deterministic annealing filter only, and the material of the stations
# (station_material.hpp), a file of the engine, are not installed; the tests reach them in the build tree.

set(CORE_HDRS kalman/state.hpp kalman/particle.hpp kalman/propagator.hpp kalman/material.hpp
              kalman/measurement.hpp kalman/track.hpp kalman/daf.hpp kalman/session.hpp)
set(BRIDGE_HDRS kalman_bridge/track_conversion.hpp kalman_bridge/hypothesis_summary.hpp kalman_bridge/hypothesis.hpp
                kalman_bridge/kalman_wire.hpp)

sandreco_add_complex_data(sand_tracker_kalman_engine EXPORT_HEADERS engine.hpp ${CORE_HDRS} ${BRIDGE_HDRS})

target_sources(sand_tracker_kalman_engine
               PRIVATE station_material.hpp kalman/filter.hpp engine.cpp station_material.cpp kalman/propagator.cpp
                       kalman/material.cpp kalman/measurement.cpp kalman/filter.cpp kalman/daf.cpp kalman/session.cpp
                       kalman_bridge/track_conversion.cpp kalman_bridge/hypothesis_summary.cpp
                       kalman_bridge/hypothesis.cpp kalman_bridge/kalman_wire.cpp)

# CLHEP units and constants (header only), from the Geant4 installation, as in genie_reader. The headers are part of
# the public interface (kalman/state.hpp), so the include path is PUBLIC.
find_package(Geant4 REQUIRED)
target_include_directories(sand_tracker_kalman_engine SYSTEM PUBLIC ${Geant4_INCLUDE_DIRS})

# The mixtures of kalman/material.hpp, a public header, are boost::container::static_vector (header only): Boost is a
# dependency of the users of the library too.
find_package(Boost REQUIRED)

target_link_libraries(sand_tracker_kalman_engine PUBLIC ROOT::MathCore Boost::headers sand_magnetic_field sand_material
                                                        sand_geoinfo sand_particle_table sand_material_table
                                                        sand_tracker_tracker_calibration)
