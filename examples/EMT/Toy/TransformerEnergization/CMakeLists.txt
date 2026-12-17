gridkit_example_add_file(${CMAKE_SOURCE_DIR}/cases/EMT/Toy/TransformerEnergization.case.json)
gridkit_example_add_file(${CMAKE_SOURCE_DIR}/cases/EMT/Toy/TransformerEnergization.state.json)
gridkit_example_add_file(TransformerEnergization.solver.json)

add_test(
  NAME EMT_TransformerEnergization
  COMMAND TransientSimulation TransformerEnergization.solver.json
  WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
