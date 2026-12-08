gridkit_example_add_file(ACTIVSg200.init.json)
gridkit_example_add_file(ACTIVSg200.state.json)

set(_case_dir cases/PhasorDynamics/ACTIVSg200)
set(_case_file ${_case_dir}/ACTIVSg200.case.json)
configure_file(${CMAKE_SOURCE_DIR}/${_case_file} ${CMAKE_BINARY_DIR}/${_case_file} COPYONLY)
install(FILES ${CMAKE_SOURCE_DIR}/${_case_file} DESTINATION share/gridkit/${_case_dir})

add_test(
  NAME ACTIVSg200_initialization
  COMMAND SteadyState ACTIVSg200.init.json
  WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
