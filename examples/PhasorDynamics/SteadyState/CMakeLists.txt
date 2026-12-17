foreach(_case IN ITEMS ACTIVSg200 ACTIVSg2000)
  gridkit_example_add_file(${_case}.init.json)

  set(_case_dir cases/PhasorDynamics/${_case})
  set(_case_file ${_case_dir}/${_case}.case.json)
  configure_file(${CMAKE_SOURCE_DIR}/${_case_file} ${CMAKE_BINARY_DIR}/${_case_file} COPYONLY)
  install(FILES ${CMAKE_SOURCE_DIR}/${_case_file} DESTINATION share/gridkit/${_case_dir})
endforeach()

gridkit_example_add_file(TapController.case.json)
gridkit_example_add_file(TapController.init.json)
