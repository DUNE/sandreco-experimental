sandreco_add_test_process(sand_test_tracker_seed_finder_check)

target_sources(sand_test_tracker_seed_finder_check PRIVATE tracker_seed_finder_check.cpp)

target_link_libraries(sand_test_tracker_seed_finder_check PRIVATE ROOT::GenVector sand_geoinfo
                                                                  sand_particle_table
                                                                  sand_tracker_tracker_calibration
                                                                  sand_tracker_tracker_kalman)

# Check of the files written by seed_validation at the end of the job 512_tracker_seed_finder.json: a Boost test run
# after the job, in the directory where the job writes them (the build directory of tests/framework).
find_package(Boost COMPONENTS unit_test_framework REQUIRED)

add_executable(tracker_seed_validation_output seed_validation_output.test.cpp)
add_dependencies(tracker_seed_validation_output sandreco_version)
target_include_directories(tracker_seed_validation_output PRIVATE "${CMAKE_SOURCE_DIR}/tests/standalone")
target_link_libraries(tracker_seed_validation_output PRIVATE Boost::unit_test_framework ufw::ufw ROOT::RIO ROOT::Tree
                                                             ROOT::Hist)

add_test(NAME 512_tracker_seed_validation_output COMMAND tracker_seed_validation_output
         WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/..)
set_tests_properties(512_tracker_seed_validation_output PROPERTIES FIXTURES_REQUIRED 512_tracker_seed_finder)
