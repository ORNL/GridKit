gridkit_example_add_file(${CMAKE_SOURCE_DIR}/cases/EMT/ReintegrateRLC/ReintegrateRLC.case.json)
gridkit_example_add_file(${CMAKE_SOURCE_DIR}/cases/EMT/ReintegrateRLC/ReintegrateRLC.state.json)
add_subdirectory(reference)

foreach(scenario IN ITEMS 100us 1ms 10ms)
  gridkit_example_add_file(ReintegrateRLC.${scenario}.solver.json)
  add_test(
    NAME EMT_ReintegrateRLC_${scenario}_validation
    COMMAND TransientSimulation ReintegrateRLC.${scenario}.solver.json
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
endforeach()
