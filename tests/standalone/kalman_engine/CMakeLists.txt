include(${CMAKE_SOURCE_DIR}/tools/cmake/standalone_test.cmake)

# Tests of the engine of the Kalman library that a job cannot make: the configuration errors, and a fit through the
# material of the stations. The executable builds a ufw context with the geometry of the sandreco data in the image; the
# engine in a job is tested in tests/framework/042_kalman_engine.json.
file(GLOB TEST_SRCS RELATIVE ${CMAKE_CURRENT_SOURCE_DIR} *.test.cpp)

foreach(testSrc ${TEST_SRCS})
  get_filename_component(testName ${testSrc} NAME_WE)
  add_executable(${testName} ${testSrc})
  add_test_with_libs(${testName} sand_tracker_kalman_engine sand_tracker_tracker_material sand_root_tgeomanager)
endforeach(testSrc)
