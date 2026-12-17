include(${CMAKE_SOURCE_DIR}/tools/cmake/standalone_test.cmake)

# The material types alone: no geometry, no Geant4 libraries
add_executable(material_types material_types.test.cpp)
add_test_with_libs(material_types sand_material)

# sand::material_table with the geometry of the sandreco data in the image, in a ufw context built by the test. The
# test reads the Geant4 materials and the density effect table directly, to compare with them.
find_package(Geant4 REQUIRED)
add_executable(material_table material_table.test.cpp)
target_include_directories(material_table SYSTEM PRIVATE ${Geant4_INCLUDE_DIRS})
add_test_with_libs(material_table sand_material_table sand_root_tgeomanager ROOT::Geom Geant4::G4materials)

# Manual check, not a test: material_gdml_check compares the table with the materials that Geant4 builds from the GDML
# of the simulation (see the file; the numbers are in the README of the component). It is built with the tests, so
# that it follows the library, but ctest does not run it: reading a whole GDML geometry is slow and the GDML of the
# validation samples is not in the image.
add_executable(material_gdml_check material_gdml_check.cpp)
target_include_directories(material_gdml_check SYSTEM PRIVATE ${Geant4_INCLUDE_DIRS})
target_link_libraries(material_gdml_check PRIVATE ufw::ufw sand_material_table sand_root_tgeomanager Geant4::G4persistency
                                                  Geant4::G4materials)
