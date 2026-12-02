gridkit_example_add_file(${CMAKE_SOURCE_DIR}/cases/PhasorDynamics/ACTIVSg500/ACTIVSg500.case.json)
gridkit_example_add_file(
  ${CMAKE_SOURCE_DIR}/cases/PhasorDynamics/ACTIVSg500/ACTIVSg500.steady.state.json)
gridkit_example_add_file(ACTIVSg500.solver.json)

add_test(
  NAME ACTIVSg500_steady_state_fault
  COMMAND DynamicSimulation ACTIVSg500.solver.json
  WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
