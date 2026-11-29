include(${CMAKE_SOURCE_DIR}/tools/cmake/standalone_test.cmake)

file(GLOB TEST_SRCS RELATIVE ${CMAKE_CURRENT_SOURCE_DIR} *.test.cpp)

# The field types alone: no geometry, no sand_geoinfo
foreach(testSrc ${TEST_SRCS})
  get_filename_component(testName ${testSrc} NAME_WE)
  add_executable(${testName} ${testSrc})
  add_test_with_libs(${testName} sand_magnetic_field)
endforeach(testSrc)
