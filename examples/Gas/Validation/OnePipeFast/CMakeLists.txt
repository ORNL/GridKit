gridkit_example_add_file(OnePipeFast.case.json)
gridkit_example_add_file(OnePipeFast.state.json)
gridkit_example_add_file(OnePipeFast.solver.json)
add_subdirectory(reference)

add_test(
  NAME OnePipeFast_validation
  COMMAND DynamicSimulation OnePipeFast.solver.json
  WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
