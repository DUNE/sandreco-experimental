# Two libraries in this directory, both with headers reachable as <material/...>:
#  - sand_material, the types: material properties, layers, the material model interface and the list of layers. No
#    geometry and no Geant4 libraries, so the core of the tracker Kalman filter links it without
#    loading a geometry.
#  - sand_material_table, the global complex data sand::material_table: the properties of the materials of the
#    geometry, with the mean excitation energy and the density effect parameters from the Geant4 materials library.

set(TYPE_HDRS material_properties.hpp material_model.hpp material_map.hpp)

sandreco_add_complex_data(sand_material EXPORT_HEADERS ${TYPE_HDRS})

target_sources(sand_material PRIVATE material_model.cpp material_map.cpp)

# sand::pos_3d (common/sand.h)
target_link_libraries(sand_material PUBLIC ROOT::GenVector)

set(TABLE_HDRS material_table.hpp)

sandreco_add_complex_data(sand_material_table EXPORT_HEADERS ${TABLE_HDRS})

target_sources(sand_material_table PRIVATE material_table.cpp)

# Geant4: only the materials library (with its dependencies G4global, G4intercoms and G4clhep) and its headers, which
# are not part of the interface of sand::material_table.
find_package(Geant4 REQUIRED)
target_include_directories(sand_material_table SYSTEM PRIVATE ${Geant4_INCLUDE_DIRS})

target_link_libraries(sand_material_table PUBLIC sand_material PRIVATE sand_root_tgeomanager ROOT::Geom
                                                                       Geant4::G4materials)
