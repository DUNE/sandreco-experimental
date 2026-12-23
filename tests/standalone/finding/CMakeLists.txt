include(${CMAKE_SOURCE_DIR}/tools/cmake/standalone_test.cmake)

# The track finding library on constructed wires and planes, without the module: the checks of its settings, the
# functions of finding.hpp and road_daf.hpp
add_executable(tracker_finding tracker_finding.test.cpp)
add_test_with_libs(tracker_finding sand_tracker_finding sand_tracker_kalman_engine)
