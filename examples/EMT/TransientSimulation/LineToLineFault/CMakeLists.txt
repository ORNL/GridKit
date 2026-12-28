gridkit_example_add_file(${CMAKE_SOURCE_DIR}/cases/EMT/MARSPittsburg/MARSPittsburg.case.json)
gridkit_example_add_file(${CMAKE_SOURCE_DIR}/cases/EMT/MARSPittsburg/MARSPittsburg.state.json)
gridkit_example_add_file(MARSPittsburg.solver.json)

add_test(
  NAME EMT_MARSPittsburg_line_to_line_fault
  COMMAND TransientSimulation MARSPittsburg.solver.json
  WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
