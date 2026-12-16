# Logging and exceptions through the framework in the tracker components (check_framework_logging.py): no raw throw,
# no direct printing or spdlog call. The code files of the src/ part of the scanned folders are copied at configure
# time, as tests/docs does for the Markdown files, for the CI test job that deletes src/ before ctest.
find_package(Python3 REQUIRED COMPONENTS Interpreter)
execute_process(COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_framework_logging.py --print-scope
                OUTPUT_VARIABLE framework_logging_scope COMMAND_ERROR_IS_FATAL ANY)
foreach(folder IN LISTS framework_logging_scope)
  if(folder MATCHES "^src/")
    file(GLOB_RECURSE scope_code CONFIGURE_DEPENDS RELATIVE ${CMAKE_SOURCE_DIR}
         ${CMAKE_SOURCE_DIR}/${folder}/*.h ${CMAKE_SOURCE_DIR}/${folder}/*.hh ${CMAKE_SOURCE_DIR}/${folder}/*.hpp
         ${CMAKE_SOURCE_DIR}/${folder}/*.hxx ${CMAKE_SOURCE_DIR}/${folder}/*.c ${CMAKE_SOURCE_DIR}/${folder}/*.cc
         ${CMAKE_SOURCE_DIR}/${folder}/*.cpp ${CMAKE_SOURCE_DIR}/${folder}/*.cxx ${CMAKE_SOURCE_DIR}/${folder}/*.icc
         ${CMAKE_SOURCE_DIR}/${folder}/*.tpp)
    foreach(code IN LISTS scope_code)
      configure_file(${CMAKE_SOURCE_DIR}/${code} ${CMAKE_CURRENT_BINARY_DIR}/logging_sources/${code} COPYONLY)
    endforeach()
  endif()
endforeach()
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/check_framework_logging.py)

add_test(NAME framework_logging
         COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_framework_logging.py --root ${CMAKE_SOURCE_DIR}
                 --overlay ${CMAKE_CURRENT_BINARY_DIR}/logging_sources)

# Reconstruction must not depend on the Monte Carlo truth (check_mc_truth_boundary.py, allow-list there).
#
# Link level: at the end of the configuration of the top directory, when every target exists, the link graph of the
# build is written to mc_truth_link_graph.txt: one line per target with its source directory and the targets in its
# LINK_LIBRARIES and INTERFACE_LINK_LIBRARIES (generator expressions read as text, aliases resolved). It is read by
# the test, in the CI test job too, which keeps build/tests but deletes src/ and cannot configure again.
function(sandreco_collect_targets dir out)
  get_property(targets DIRECTORY ${dir} PROPERTY BUILDSYSTEM_TARGETS)
  get_property(subdirs DIRECTORY ${dir} PROPERTY SUBDIRECTORIES)
  foreach(sub IN LISTS subdirs)
    sandreco_collect_targets(${sub} sub_targets)
    list(APPEND targets ${sub_targets})
  endforeach()
  set(${out} ${targets} PARENT_SCOPE)
endfunction()

function(sandreco_write_link_graph file)
  sandreco_collect_targets(${CMAKE_SOURCE_DIR} targets)
  set(graph "")
  foreach(tgt IN LISTS targets)
    get_target_property(source_dir ${tgt} SOURCE_DIR)
    file(RELATIVE_PATH folder ${CMAKE_SOURCE_DIR} ${source_dir})
    set(items "")
    foreach(property LINK_LIBRARIES INTERFACE_LINK_LIBRARIES)
      get_target_property(value ${tgt} ${property})
      if(value)
        list(APPEND items ${value})
      endif()
    endforeach()
    set(links "")
    foreach(item IN LISTS items)
      string(REGEX MATCHALL "[A-Za-z0-9_.+-]+(::[A-Za-z0-9_.+-]+)*" tokens "${item}")
      foreach(token IN LISTS tokens)
        if(TARGET ${token})
          get_target_property(aliased ${token} ALIASED_TARGET)
          if(aliased)
            set(token ${aliased})
          endif()
          list(APPEND links ${token})
        endif()
      endforeach()
    endforeach()
    list(REMOVE_DUPLICATES links)
    string(APPEND graph "${tgt}\t${folder}\t${links}\n")
  endforeach()
  file(WRITE ${file} "${graph}")
endfunction()

set(mc_truth_link_graph ${CMAKE_CURRENT_BINARY_DIR}/mc_truth_link_graph.txt)
# The arguments of a deferred call are evaluated when it runs, in the top directory: the path is expanded now.
cmake_language(EVAL CODE "cmake_language(DEFER DIRECTORY [[${CMAKE_SOURCE_DIR}]] \
                                          CALL sandreco_write_link_graph [[${mc_truth_link_graph}]])")

# Source level: the code files of the src/ part of the source scope are copied, as for framework_logging.
execute_process(COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_mc_truth_boundary.py
                        --print-source-scope OUTPUT_VARIABLE mc_truth_source_scope COMMAND_ERROR_IS_FATAL ANY)
foreach(folder IN LISTS mc_truth_source_scope)
  if(folder MATCHES "^src(/|$)")
    file(GLOB_RECURSE scope_code CONFIGURE_DEPENDS RELATIVE ${CMAKE_SOURCE_DIR}
         ${CMAKE_SOURCE_DIR}/${folder}/*.h ${CMAKE_SOURCE_DIR}/${folder}/*.hh ${CMAKE_SOURCE_DIR}/${folder}/*.hpp
         ${CMAKE_SOURCE_DIR}/${folder}/*.hxx ${CMAKE_SOURCE_DIR}/${folder}/*.c ${CMAKE_SOURCE_DIR}/${folder}/*.cc
         ${CMAKE_SOURCE_DIR}/${folder}/*.cpp ${CMAKE_SOURCE_DIR}/${folder}/*.cxx ${CMAKE_SOURCE_DIR}/${folder}/*.icc
         ${CMAKE_SOURCE_DIR}/${folder}/*.tpp)
    foreach(code IN LISTS scope_code)
      configure_file(${CMAKE_SOURCE_DIR}/${code} ${CMAKE_CURRENT_BINARY_DIR}/mc_truth_sources/${code} COPYONLY)
    endforeach()
  endif()
endforeach()
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/check_mc_truth_boundary.py)

add_test(NAME mc_truth_boundary
         COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_mc_truth_boundary.py --root ${CMAKE_SOURCE_DIR}
                 --graph ${mc_truth_link_graph} --overlay ${CMAKE_CURRENT_BINARY_DIR}/mc_truth_sources)

# The form and canonical layout of the reference configurations of the tracker chain (config/tracker, read by
# tools/config/reference_config.py), and the tables of docs/tracker and docs/kalman/usage.md (tracker_ideal_tracks)
# generated from them. These folders are kept by the CI test job. That each reference has exactly the keys of its
# module is checked by the standalone test tracker_reference_configurations.
file(GLOB tracker_references CONFIGURE_DEPENDS ${CMAKE_SOURCE_DIR}/config/tracker/*.json)
add_test(NAME reference_configurations_form COMMAND ${Python3_EXECUTABLE}
                                                    ${CMAKE_SOURCE_DIR}/tools/config/reference_config.py check
                                                    ${tracker_references})
file(GLOB tracker_pages CONFIGURE_DEPENDS ${CMAKE_SOURCE_DIR}/docs/tracker/*.md)
list(APPEND tracker_pages ${CMAKE_SOURCE_DIR}/docs/kalman/usage.md)
add_test(NAME reference_configurations_docs COMMAND ${Python3_EXECUTABLE}
                                                    ${CMAKE_SOURCE_DIR}/tools/config/reference_config.py docs --check
                                                    ${tracker_pages})
