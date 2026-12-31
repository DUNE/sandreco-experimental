include(${CMAKE_SOURCE_DIR}/tools/cmake/standalone_test.cmake)

# The wires of the geometry: a context with the drift geometry of the sandreco data in the image and sand::geoinfo
add_executable(kalman_wire kalman_wire.test.cpp)
add_test_with_libs(kalman_wire sand_tracker_kalman_engine sand_geoinfo sand_root_tgeomanager)
