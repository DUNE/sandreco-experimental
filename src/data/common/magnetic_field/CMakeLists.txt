set(HDRS magnetic_field.hpp uniform_field.hpp)

sandreco_add_complex_data(sand_magnetic_field EXPORT_HEADERS ${HDRS})

target_sources(sand_magnetic_field PRIVATE magnetic_field.cpp uniform_field.cpp)

# No geometry: the field types are used without sand_geoinfo (e.g. by the Kalman library)
target_link_libraries(sand_magnetic_field PUBLIC ROOT::GenVector)
