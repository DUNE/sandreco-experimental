# Two libraries in this directory, both with headers reachable as <kalman/...>:
#  - sand_tracker_kalman, the core: state, propagator, material, measurement models, update, smoother, deterministic
#    annealing filter on a kalman::track, and session. It takes the field as a sand::field_probe, the particle as a
#    particle_hypothesis and the material as a sand::material_probe, and does not depend on the geometry nor on the
#    particle table, so its tests load no geometry. Of the material component it links only the types
#    (sand_material), not sand_material_table, which links the geometry and Geant4.
#  - sand_tracker_kalman_engine, the engine layer: the complex data object engine, with the field of sand::geoinfo
#    and the material of the tracker stations (station_material_budget, from sand::geoinfo::tracker_info and
#    sand::material_table), the conversion from PDG code to particle hypothesis with sand::particle_table, and the
#    tracker hit of a digit (sand::tracker::hit, with the wire of sand::geoinfo and the calibration of the engine), and
#    the conversions between kalman::track and sand::tracker::track.

set(CORE_HDRS state.hpp particle.hpp propagator.hpp material.hpp drift_model.hpp measurement.hpp filter.hpp track.hpp
              daf.hpp session.hpp)

sandreco_add_complex_data(sand_tracker_kalman EXPORT_HEADERS ${CORE_HDRS})

target_sources(sand_tracker_kalman PRIVATE propagator.cpp material.cpp measurement.cpp filter.cpp daf.cpp session.cpp)

# CLHEP units and constants (header only), from the Geant4 installation, as in genie_reader. The headers are part of
# the public interface (state.hpp), so the include path is PUBLIC.
find_package(Geant4 REQUIRED)
target_include_directories(sand_tracker_kalman SYSTEM PUBLIC ${Geant4_INCLUDE_DIRS})

target_link_libraries(sand_tracker_kalman PUBLIC ROOT::MathCore sand_magnetic_field sand_material)

set(ENGINE_HDRS engine.hpp hypothesis.hpp station_material.hpp tracker_hit.hpp track_conversion.hpp)

sandreco_add_complex_data(sand_tracker_kalman_engine EXPORT_HEADERS ${ENGINE_HDRS})

target_sources(sand_tracker_kalman_engine PRIVATE engine.cpp hypothesis.cpp station_material.cpp tracker_hit.cpp
                                                  track_conversion.cpp)

target_link_libraries(sand_tracker_kalman_engine PUBLIC sand_tracker_kalman sand_geoinfo sand_particle_table
                                                        sand_material_table)
