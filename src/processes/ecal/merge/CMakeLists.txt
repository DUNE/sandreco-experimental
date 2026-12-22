sandreco_add_process(sand_ecal_merge)

target_sources(sand_ecal_merge PRIVATE merge.cpp)

target_link_libraries(sand_ecal_merge PRIVATE sand_ecal_clustering)
