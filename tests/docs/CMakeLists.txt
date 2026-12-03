# Link check of the documentation, without Doxygen: the links of the pages in docs/ and the links into docs/kalman/
# (check_kalman_links.py). The CI test job deletes src/ before ctest, so the Markdown files of src/ are copied here at
# configure time; the script uses the copy only when src/ is missing.
find_package(Python3 REQUIRED COMPONENTS Interpreter)

file(GLOB_RECURSE src_markdown CONFIGURE_DEPENDS RELATIVE ${CMAKE_SOURCE_DIR} ${CMAKE_SOURCE_DIR}/src/*.md)
foreach(markdown IN LISTS src_markdown)
  configure_file(${CMAKE_SOURCE_DIR}/${markdown} ${CMAKE_CURRENT_BINARY_DIR}/sources/${markdown} COPYONLY)
endforeach()

add_test(NAME docs_kalman_links
         COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_kalman_links.py --root ${CMAKE_SOURCE_DIR}
                 --overlay ${CMAKE_CURRENT_BINARY_DIR}/sources)
