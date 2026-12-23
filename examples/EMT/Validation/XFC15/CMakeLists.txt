gridkit_example_add_file(${CMAKE_SOURCE_DIR}/cases/EMT/XFC15/XFC15.case.json)
gridkit_example_add_file(${CMAKE_SOURCE_DIR}/cases/EMT/XFC15/XFC15.state.json)

gridkit_example_add_file(XFC15.SteadyState.solver.json)
add_subdirectory(reference)

foreach(scenario IN ITEMS PowerStep VoltageStep)
  gridkit_example_add_file(XFC15.${scenario}.solver.json)
  add_test(
    NAME EMT_XFC15_${scenario}_validation
    COMMAND TransientSimulation XFC15.${scenario}.solver.json
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
endforeach()
