include(${CMAKE_SOURCE_DIR}/tools/cmake/standalone_test.cmake)

add_executable(tracker_material tracker_material.test.cpp)
add_test_with_libs(tracker_material sand_tracker_tracker_material sand_tracker_tracker_calibration sand_geoinfo
                   sand_material_table sand_root_tgeomanager)
