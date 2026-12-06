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
