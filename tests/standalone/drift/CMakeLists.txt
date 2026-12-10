include(${CMAKE_SOURCE_DIR}/tools/cmake/standalone_test.cmake)

find_package(EDepSim NAMES EDepSim REQUIRED)

# Tests of the drift digitization processes on wires built by hand: <name>.test.cpp tests the process library
# sand_drift_<name>.
file(GLOB TEST_SRCS RELATIVE ${CMAKE_CURRENT_SOURCE_DIR} *.test.cpp)

foreach(testSrc ${TEST_SRCS})
  get_filename_component(testName ${testSrc} NAME_WE)
  add_executable(${testName} ${testSrc})
  target_include_directories(${testName} PRIVATE ${CMAKE_SOURCE_DIR}/src/data/common ${CMAKE_SOURCE_DIR}/include/common)
  add_test_with_libs(${testName} sand_drift_${testName} sand_geoinfo sand_edep_reader EDepSim::edepsim_io)
  # an endless digitization loop is one of the defects these tests guard against
  set_tests_properties(${testName} PROPERTIES TIMEOUT 60)
endforeach(testSrc)
