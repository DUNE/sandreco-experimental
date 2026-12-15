sandreco_add_process(sand_grain_prior_wrapper)

target_sources(sand_grain_prior_wrapper PRIVATE prior_wrapper.cpp)

# pybind11::embed is already pulled in transitively by ufw::ufw (ufw::pyprocess is built on it),
# but this module uses pybind11 headers directly, so link it explicitly.
target_link_libraries(sand_grain_prior_wrapper PRIVATE sand_geoinfo pybind11::embed)

set(PYTHON_SOURCES prior.py)

install(FILES ${PYTHON_SOURCES} DESTINATION "${CMAKE_INSTALL_LIBDIR}/sandreco/python/")
