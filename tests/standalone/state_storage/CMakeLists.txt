include(${CMAKE_SOURCE_DIR}/tools/cmake/standalone_test.cmake)

add_executable(tracker_state_storage state_storage.test.cpp)
target_include_directories(tracker_state_storage PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}")
# duneanaobj: the streamer has the dictionary of the CAF types, and does not link their library
add_test_with_libs(tracker_state_storage sand_root_tree_streamer duneanaobj::StandardRecord ROOT::RIO ROOT::Tree
                   ROOT::MathCore)

# The dictionary of the collection of the test; the one of sand::tracker::state is in sand_root_tree_streamer
ROOT_GENERATE_DICTIONARY(tracker_state_storage_dictionary stored_states.h MODULE tracker_state_storage
                         LINKDEF linkdef.h)
