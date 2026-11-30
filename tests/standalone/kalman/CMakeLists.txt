include(${CMAKE_SOURCE_DIR}/tools/cmake/standalone_test.cmake)

# Tests of the core of the Kalman library: no geometry and no particle table. The engine layer is tested in
# tests/standalone/kalman_engine and tests/framework/042_kalman_engine.json.
file(GLOB TEST_SRCS RELATIVE ${CMAKE_CURRENT_SOURCE_DIR} *.test.cpp)

foreach(testSrc ${TEST_SRCS})
  get_filename_component(testName ${testSrc} NAME_WE)
  add_executable(${testName} ${testSrc})
  add_test_with_libs(${testName} sand_tracker_kalman)
endforeach(testSrc)
