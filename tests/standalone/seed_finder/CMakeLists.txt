include(${CMAKE_SOURCE_DIR}/tools/cmake/standalone_test.cmake)

# The parts of the module sand::tracker::seed_finder, one test each: they link the library of the module and include the
# headers from its folder
function(add_seed_finder_test name)
  add_executable(${name} ${name}.test.cpp)
  target_include_directories(${name} PRIVATE ${CMAKE_SOURCE_DIR}/src/processes/tracker/seed_finder)
  add_test_with_libs(${name} sand_tracker_seed_finder sand_tracker_kalman_engine ${ARGN})
endfunction()

add_seed_finder_test(seed_finder_space_points)
add_seed_finder_test(seed_finder_point_triplets sand_magnetic_field)
add_seed_finder_test(seed_finder_time_fit sand_tracker_tracker_kalman sand_geoinfo sand_root_tgeomanager)
add_seed_finder_test(seed_finder_config)
