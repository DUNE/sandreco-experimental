include(${CMAKE_SOURCE_DIR}/tools/cmake/standalone_test.cmake)

file(GLOB TEST_SRCS RELATIVE ${CMAKE_CURRENT_SOURCE_DIR} *.test.cpp)

# CLHEP units (header only) from the Geant4 installation, for the expected densities
find_package(Geant4 REQUIRED)

foreach(testSrc ${TEST_SRCS})
  get_filename_component(testName ${testSrc} NAME_WE)
  add_executable(${testName} ${testSrc})
  add_test_with_libs(${testName} sand_root_tgeomanager ROOT::Geom)
  target_include_directories(${testName} SYSTEM PRIVATE ${Geant4_INCLUDE_DIRS})
endforeach(testSrc)
