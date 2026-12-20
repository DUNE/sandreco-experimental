# sand_tracker_kalman_engine, the fit service of the Kalman library, headers reachable as <kalman_engine/...>: the
# complex data object sand::tracker::kalman::engine (engine.hpp), configured once in "globals", which makes the
# sessions with the field of sand::geoinfo and the material of the tracker stations (station_material.hpp,
# station_material_budget, from sand::geoinfo::tracker_info and sand::material_table). The library keeps the name it
# had in src/data/tracker/kalman: ufw loads it by the class name of the global.

sandreco_add_complex_data(sand_tracker_kalman_engine EXPORT_HEADERS engine.hpp station_material.hpp)

target_sources(sand_tracker_kalman_engine PRIVATE engine.cpp station_material.cpp)

target_link_libraries(sand_tracker_kalman_engine PUBLIC sand_tracker_kalman sand_geoinfo sand_material_table)
