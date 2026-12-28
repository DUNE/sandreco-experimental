include(${CMAKE_SOURCE_DIR}/tools/cmake/standalone_test.cmake)

# Tests of the Kalman formulas and of the annealing filter: no geometry and no particle table. The engine is tested in
# tests/standalone/kalman_engine and tests/framework/042_kalman_engine.json, the bridge in
# tests/standalone/kalman_bridge.
file(GLOB TEST_SRCS RELATIVE ${CMAKE_CURRENT_SOURCE_DIR} *.test.cpp)

foreach(testSrc ${TEST_SRCS})
  get_filename_component(testName ${testSrc} NAME_WE)
  add_executable(${testName} ${testSrc})
  add_test_with_libs(${testName} sand_tracker_kalman_engine)
endforeach(testSrc)

# Manual study, not a test: daf_toy_study gives the numbers of docs/kalman/validation.md, section "Deterministic
# annealing filter on toy tracks" (several minutes in a Debug build). It is built with the tests, so that it follows
# the library, but ctest does not run it.
add_executable(daf_toy_study daf_toy_study.cpp)
target_link_libraries(daf_toy_study PRIVATE Boost::unit_test_framework ufw::ufw sand_tracker_kalman_engine)
