include(${CMAKE_SOURCE_DIR}/tools/cmake/standalone_test.cmake)

# The parts of the module sand::tracker::track_fitter, one test each: they link the library of the module and include
# the headers from its folder
function(add_track_fitter_test name)
  add_executable(${name} ${name}.test.cpp)
  target_include_directories(${name} PRIVATE ${CMAKE_SOURCE_DIR}/src/processes/tracker/track_fitter)
  add_test_with_libs(${name} sand_tracker_track_fitter sand_tracker_kalman_engine sand_tracker_tracker_kalman
                     sand_tracker_tracker_calibration sand_geoinfo sand_root_tgeomanager)
endfunction()

add_track_fitter_test(track_fitter_filter_and_smooth)
add_track_fitter_test(track_fitter_annealing)
# With the material of the geometry: a program has one material
add_track_fitter_test(track_fitter_slow_proton)
add_track_fitter_test(track_fitter_config)
