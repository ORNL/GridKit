add_subdirectory(Validation)

find_package(Python3 QUIET COMPONENTS Interpreter)
if(NOT Python3_Interpreter_FOUND)
  message(STATUS "Skipping the Texas7k gas examples (Python 3 prepares the case monitors)")
  return()
endif()

set(case_dir ${CMAKE_SOURCE_DIR}/cases/PhasorDynamics/Texas7k)
set(monitored_case ${CMAKE_CURRENT_BINARY_DIR}/Texas7k.case.json)
set_property(
  DIRECTORY
  APPEND
  PROPERTY CMAKE_CONFIGURE_DEPENDS ${case_dir}/Texas7k.case.json monitors.py)
execute_process(
  COMMAND
    ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/monitors.py ${case_dir}/Texas7k.case.json
    ${monitored_case}
  RESULT_VARIABLE status)
if(NOT
   status
   EQUAL
   0)
  message(FATAL_ERROR "Could not prepare the Texas7k case monitors")
endif()
gridkit_example_current_install_path(install_dir)
install(FILES ${monitored_case} DESTINATION ${install_dir})
gridkit_example_add_file(${case_dir}/Texas7k.state.json)

add_subdirectory(BusFault)
add_subdirectory(GasWithdrawal)
