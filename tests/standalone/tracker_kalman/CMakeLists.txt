include(${CMAKE_SOURCE_DIR}/tools/cmake/standalone_test.cmake)

add_executable(tracker_kalman tracker_kalman.test.cpp)
add_test_with_libs(tracker_kalman sand_tracker_tracker_kalman sand_tracker_tracker_material sand_geoinfo
                   sand_root_tgeomanager)
