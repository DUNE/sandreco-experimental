include(${CMAKE_SOURCE_DIR}/tools/cmake/standalone_test.cmake)

# The generic tools of include/common/utils, header only
add_executable(settings_checks settings_checks.test.cpp)
add_test_with_libs(settings_checks)
add_executable(settings_reader settings_reader.test.cpp)
add_test_with_libs(settings_reader)
