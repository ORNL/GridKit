gridkit_example_add_file(Texas7k.GasWithdrawal.solver.json)
gridkit_example_add_file(Texas7k.GasWithdrawal.300s.solver.json)

add_test(
  NAME GasWithdrawal_Texas7k
  COMMAND DynamicSimulation Texas7k.GasWithdrawal.solver.json
  WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
