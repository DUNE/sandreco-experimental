# sand_tracker_time_windows, layer 0 of the tracker chain (docs/tracker/architecture.md), headers reachable as
# <time_windows/...>: the time windows of the store of tracker hits and the hits of each window (time_windows.hpp), in
# the time order of the store (a detail of time_windows.cpp). Used by the spill slicer, the seed finder and the track
# finder. It links no other library of the chain.

sandreco_add_complex_data(sand_tracker_time_windows EXPORT_HEADERS time_windows.hpp)

target_sources(sand_tracker_time_windows PRIVATE time_windows.cpp)

target_link_libraries(sand_tracker_time_windows PUBLIC ROOT::Core ROOT::MathCore ROOT::GenVector)
