sandreco_add_process(sand_ecal_clustering)

target_sources(sand_ecal_clustering PRIVATE hit.cpp)

target_link_libraries(sand_ecal_clustering PUBLIC sandreco)
