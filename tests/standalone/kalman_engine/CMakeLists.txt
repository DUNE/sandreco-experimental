include(${CMAKE_SOURCE_DIR}/tools/cmake/standalone_test.cmake)

# Tests of the engine layer of the Kalman library that need several engines or a job that fails: the configuration
# errors, and sand::geoinfo without a field. Each executable builds a ufw context with the geometry of the sandreco
# data in the image; the rest of the engine is tested in tests/framework/042_kalman_engine.json.
file(GLOB TEST_SRCS RELATIVE ${CMAKE_CURRENT_SOURCE_DIR} *.test.cpp)

foreach(testSrc ${TEST_SRCS})
  get_filename_component(testName ${testSrc} NAME_WE)
  add_executable(${testName} ${testSrc})
  add_test_with_libs(${testName} sand_tracker_kalman_engine sand_root_tgeomanager)
endforeach(testSrc)
