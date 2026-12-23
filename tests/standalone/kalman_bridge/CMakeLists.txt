include(${CMAKE_SOURCE_DIR}/tools/cmake/standalone_test.cmake)

# The bridge between the tracker types and the Kalman library: the conversions and the hypotheses on constructed
# tracks, no geometry, no job
add_executable(track_conversion track_conversion.test.cpp)
add_test_with_libs(track_conversion sand_tracker_kalman_engine)

add_executable(hypothesis hypothesis.test.cpp)
add_test_with_libs(hypothesis sand_tracker_kalman_engine)

# The wires of the geometry: a context with the drift geometry of the sandreco data in the image and sand::geoinfo
add_executable(kalman_wire kalman_wire.test.cpp)
add_test_with_libs(kalman_wire sand_tracker_kalman_engine sand_geoinfo sand_root_tgeomanager)
