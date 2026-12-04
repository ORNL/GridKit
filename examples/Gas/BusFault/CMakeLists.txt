gridkit_example_add_file(Texas7k.BusFault.solver.json)

add_test(
  NAME BusFault_Texas7k
  COMMAND DynamicSimulation Texas7k.BusFault.solver.json
  WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
