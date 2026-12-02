gridkit_example_add_file(${CMAKE_SOURCE_DIR}/cases/PhasorDynamics/Toy/ThreeBusGenrou.case.json)
gridkit_example_add_file(${CMAKE_SOURCE_DIR}/cases/PhasorDynamics/Toy/ThreeBusGenrou.state.json)
gridkit_example_add_file(ThreeBusGenrou.solver.json)

add_test(
  NAME ThreeBusGenrou_line_switching
  COMMAND DynamicSimulation ThreeBusGenrou.solver.json
  WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
