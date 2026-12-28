gridkit_example_add_file(${CMAKE_SOURCE_DIR}/cases/EMT/WECC240ParaEMT/WECC240ParaEMT.case.json)
gridkit_example_add_file(${CMAKE_SOURCE_DIR}/cases/EMT/WECC240ParaEMT/WECC240ParaEMT.state.json)
gridkit_example_add_file(WECC240ParaEMT.solver.json)

add_test(
  NAME EMT_WECC240_generator_trip
  COMMAND TransientSimulation WECC240ParaEMT.solver.json
  WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
