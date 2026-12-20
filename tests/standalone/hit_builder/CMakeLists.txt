include(${CMAKE_SOURCE_DIR}/tools/cmake/standalone_test.cmake)

# make_hit(), the hit of a digit, in the library of the module tracker_hit_builder: exact checks on a known wire
add_executable(make_hit make_hit.test.cpp)
add_test_with_libs(make_hit sand_tracker_tracker_hit_builder sand_tracker_kalman sand_geoinfo)
