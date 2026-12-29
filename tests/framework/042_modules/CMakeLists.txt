sandreco_add_test_process(sand_test_kalman_engine)

target_sources(sand_test_kalman_engine PRIVATE kalman_engine.cpp)

target_link_libraries(sand_test_kalman_engine PRIVATE sand_tracker_kalman_engine
                                                       sand_tracker_tracker_material)
