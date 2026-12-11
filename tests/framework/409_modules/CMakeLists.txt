# Check of the files written by tracker_validation at the end of the job 409_tracker_validation.json: a Boost test run
# after the job, in the directory where the job writes them (the build directory of tests/framework).
find_package(Boost COMPONENTS unit_test_framework REQUIRED)

add_executable(tracker_validation_output validation_output.test.cpp)
add_dependencies(tracker_validation_output sandreco_version)
target_include_directories(tracker_validation_output PRIVATE "${CMAKE_SOURCE_DIR}/tests/standalone")
target_link_libraries(tracker_validation_output PRIVATE Boost::unit_test_framework ufw::ufw ROOT::RIO ROOT::Tree
                                                        ROOT::Hist)

add_test(NAME 409_tracker_validation_output COMMAND tracker_validation_output
         WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/..)
set_tests_properties(409_tracker_validation_output PROPERTIES FIXTURES_REQUIRED 409_tracker_validation)
