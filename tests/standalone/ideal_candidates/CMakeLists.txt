include(${CMAKE_SOURCE_DIR}/tools/cmake/standalone_test.cmake)

# The configuration of the module ideal_candidates: valid values, a missing key, wrong values
add_executable(ideal_candidates_config ideal_candidates_config.test.cpp)
add_test_with_libs(ideal_candidates_config sand_tracker_ideal_candidates ROOT::Core ROOT::GenVector)
