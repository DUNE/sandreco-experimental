sandreco_add_process(sand_ecal_clustering)

target_sources(sand_ecal_clustering PRIVATE clustering_utilities.cpp)

target_include_directories(sand_ecal_clustering PUBLIC $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/..>)

target_link_libraries(sand_ecal_clustering PUBLIC ROOT::MathCore)
