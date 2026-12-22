# sand_tracker_time_windows, layer 0 of the tracker chain (docs/tracker/architecture.md), headers reachable as
# <time_windows/...>: the time order of the store of tracker hits (timed_hit.hpp) and the time windows of a store, the
# hits of each window and the two time tests (time_windows.hpp). Used by the spill slicer, the seed finder, the track
# finder, the seed library and the finding library. It links no other library of the chain.

sandreco_add_complex_data(sand_tracker_time_windows EXPORT_HEADERS timed_hit.hpp time_windows.hpp)

target_sources(sand_tracker_time_windows PRIVATE timed_hit.cpp time_windows.cpp)

target_link_libraries(sand_tracker_time_windows PUBLIC ROOT::Core ROOT::MathCore ROOT::GenVector)
