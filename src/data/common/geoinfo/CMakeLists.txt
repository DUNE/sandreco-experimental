set(HDRS drift_info.hpp 
         generic_drift_info.hpp
         ecal_info.hpp
         grain_info.hpp
         stt_info.hpp
         tracker_info.hpp
         tracker_material.hpp
         subdetector_info.hpp
         geoinfo.hpp
         position_info.hpp)

sandreco_add_complex_data(sand_geoinfo EXPORT_HEADERS ${HDRS})

#find_package(ROOT REQUIRED COMPONENTS Geom Physics Matrix MathCore RIO Tree)

target_sources(sand_geoinfo PRIVATE
               drift_info.cpp
               generic_drift_info.cpp
               ecal_info.cpp
               grain_info.cpp
               stt_info.cpp
               tracker_info.cpp
               tracker_material.cpp
               subdetector_info.cpp
               geoinfo.cpp
               BVH.hpp
               BVH.cpp
               position_info.cpp)

target_include_directories(sand_geoinfo PRIVATE ${CMAKE_SOURCE_DIR}/src/data/grain)

target_link_libraries(sand_geoinfo PUBLIC sand_magnetic_field ROOT::GenVector ROOT::Geom ROOT::MathCore ROOT::Matrix
                      PRIVATE sand_grain_geant_gdml_parser sand_root_tgeomanager)
