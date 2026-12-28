gridkit_example_add_file(${CMAKE_SOURCE_DIR}/cases/EMT/XFC15/XFC15.case.json)
gridkit_example_add_file(${CMAKE_SOURCE_DIR}/cases/EMT/XFC15/XFC15.state.json)
gridkit_example_add_file(XFC15.solver.json)
gridkit_example_add_file(${CMAKE_SOURCE_DIR}/cases/EMT/XFC150/XFC150.Bergeron.case.json)
gridkit_example_add_file(${CMAKE_SOURCE_DIR}/cases/EMT/XFC150/XFC150.Bergeron.state.json)
gridkit_example_add_file(XFC150.Bergeron.solver.json)
gridkit_example_add_file(${CMAKE_SOURCE_DIR}/cases/EMT/XFC300/XFC300.Bergeron.case.json)
gridkit_example_add_file(${CMAKE_SOURCE_DIR}/cases/EMT/XFC300/XFC300.Bergeron.state.json)
gridkit_example_add_file(XFC300.Bergeron.solver.json)

add_test(
  NAME EMT_XFC15_charging_power_step
  COMMAND TransientSimulation XFC15.solver.json
  WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})

add_test(
  NAME EMT_XFC150_charging_power_step
  COMMAND TransientSimulation XFC150.Bergeron.solver.json
  WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})

add_test(
  NAME EMT_XFC300_charging_power_step
  COMMAND TransientSimulation XFC300.Bergeron.solver.json
  WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
