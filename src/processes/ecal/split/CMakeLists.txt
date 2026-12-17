sandreco_add_process(sand_ecal_split)

target_sources(sand_ecal_split PRIVATE split.cpp)

target_link_libraries(sand_ecal_split PRIVATE sand_ecal_clustering)
