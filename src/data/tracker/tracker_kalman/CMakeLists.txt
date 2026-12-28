# sand_tracker_tracker_kalman: the formulas of the Kalman filter as plain functions, one file per concept, headers
# reachable as <tracker_kalman/...>, namespace sand::tracker::kalman. They receive the field, the material, the
# calibration of the wire and the settings as arguments.

sandreco_add_complex_data(
  sand_tracker_tracker_kalman EXPORT_HEADERS energy_loss.hpp expected_measurement.hpp material_step.hpp
  multiple_scattering.hpp propagation.hpp update.hpp wire_axes.hpp)

target_sources(
  sand_tracker_tracker_kalman PRIVATE energy_loss.cpp expected_measurement.cpp material_step.cpp
                                      multiple_scattering.cpp propagation.cpp update.cpp wire_axes.cpp)

# CLHEP units and constants (header only), from the Geant4 installation. The headers are part of the public interface
# (propagation.hpp), so the include path is PUBLIC.
find_package(Geant4 REQUIRED)
target_include_directories(sand_tracker_tracker_kalman SYSTEM PUBLIC ${Geant4_INCLUDE_DIRS})

# The mixtures of energy_loss.hpp are boost::container::static_vector (header only)
find_package(Boost REQUIRED)

target_link_libraries(
  sand_tracker_tracker_kalman PUBLIC ROOT::MathCore Boost::headers sand_geoinfo sand_magnetic_field sand_material
                                     sand_particle_table sand_tracker_tracker_calibration)
