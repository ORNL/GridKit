gridkit_example_add_file(${CMAKE_SOURCE_DIR}/cases/EMT/MARSPittsburg/MARSPittsburg.case.json)
gridkit_example_add_file(${CMAKE_SOURCE_DIR}/cases/EMT/MARSPittsburg/MARSPittsburg.state.json)
add_subdirectory(reference)

foreach(scenario IN ITEMS LineToLineFault ThreePhaseFault)
  gridkit_example_add_file(MARSPittsburg.${scenario}.solver.json)
  add_test(
    NAME EMT_MARSPittsburg_${scenario}_validation
    COMMAND TransientSimulation MARSPittsburg.${scenario}.solver.json
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
endforeach()
