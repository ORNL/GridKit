foreach(_case IN ITEMS ACTIVSg200 ACTIVSg2000)
  gridkit_example_add_file(${_case}.init.json)
  gridkit_example_add_file(${_case}.state.json)

  set(_case_dir cases/PhasorDynamics/${_case})
  set(_case_file ${_case_dir}/${_case}.case.json)
  configure_file(${CMAKE_SOURCE_DIR}/${_case_file} ${CMAKE_BINARY_DIR}/${_case_file} COPYONLY)
  install(FILES ${CMAKE_SOURCE_DIR}/${_case_file} DESTINATION share/gridkit/${_case_dir})

  add_test(
    NAME ${_case}_initialization
    COMMAND SteadyState ${_case}.init.json
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
endforeach()
