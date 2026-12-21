# sand_tracker_kalman, the core of the Kalman library, headers reachable as <kalman/...>: state, propagator, material,
# measurement models, update, smoother, deterministic annealing filter on a kalman::track, and session. It takes the
# field as a sand::field_probe, the particle as a particle_hypothesis and the material as a sand::material_probe, and
# does not depend on the geometry nor on the particle table, so its tests load no geometry. Of the material component
# it links only the types (sand_material), not sand_material_table, which links the geometry and Geant4.
# The fit service, the global sand::tracker::kalman::engine, is sand_tracker_kalman_engine
# (src/data/tracker/kalman_engine); the conversions between the tracker types and the Kalman library are
# sand_tracker_kalman_bridge (src/data/tracker/kalman_bridge).

set(CORE_HDRS state.hpp particle.hpp propagator.hpp material.hpp drift_model.hpp measurement.hpp filter.hpp track.hpp
              daf.hpp session.hpp)

sandreco_add_complex_data(sand_tracker_kalman EXPORT_HEADERS ${CORE_HDRS})

target_sources(sand_tracker_kalman PRIVATE propagator.cpp material.cpp measurement.cpp filter.cpp daf.cpp session.cpp)

# CLHEP units and constants (header only), from the Geant4 installation, as in genie_reader. The headers are part of
# the public interface (state.hpp), so the include path is PUBLIC.
find_package(Geant4 REQUIRED)
target_include_directories(sand_tracker_kalman SYSTEM PUBLIC ${Geant4_INCLUDE_DIRS})

# The mixtures of material.hpp, a public header, are boost::container::static_vector (header only): Boost is a
# dependency of the users of the core too.
find_package(Boost REQUIRED)

target_link_libraries(sand_tracker_kalman PUBLIC ROOT::MathCore Boost::headers sand_magnetic_field sand_material)
