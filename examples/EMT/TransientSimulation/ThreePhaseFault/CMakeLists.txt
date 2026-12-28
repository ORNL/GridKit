gridkit_example_add_file(${CMAKE_SOURCE_DIR}/cases/EMT/ACTIVSg200/ACTIVSg200.case.json)
gridkit_example_add_file(${CMAKE_SOURCE_DIR}/cases/EMT/ACTIVSg200/ACTIVSg200.state.json)
gridkit_example_add_file(ACTIVSg200.solver.json)
gridkit_example_add_file(${CMAKE_SOURCE_DIR}/cases/EMT/Hawaii/Hawaii.case.json)
gridkit_example_add_file(${CMAKE_SOURCE_DIR}/cases/EMT/Hawaii/Hawaii.state.json)
gridkit_example_add_file(Hawaii.solver.json)
gridkit_example_add_file(${CMAKE_SOURCE_DIR}/cases/EMT/HawaiiComplete/HawaiiComplete.case.json)
gridkit_example_add_file(${CMAKE_SOURCE_DIR}/cases/EMT/HawaiiComplete/HawaiiComplete.state.json)
gridkit_example_add_file(HawaiiComplete.solver.json)
gridkit_example_add_file(${CMAKE_SOURCE_DIR}/cases/EMT/WECC240/WECC240.case.json)
gridkit_example_add_file(${CMAKE_SOURCE_DIR}/cases/EMT/WECC240/WECC240.state.json)
gridkit_example_add_file(WECC240.solver.json)
add_subdirectory(reference)

add_test(
  NAME EMT_ACTIVSg200_three_phase_fault
  COMMAND TransientSimulation ACTIVSg200.solver.json
  WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})

add_test(
  NAME EMT_Hawaii_three_phase_fault
  COMMAND TransientSimulation Hawaii.solver.json
  WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})

add_test(
  NAME EMT_HawaiiComplete_three_phase_fault
  COMMAND TransientSimulation HawaiiComplete.solver.json
  WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})

add_test(
  NAME EMT_WECC240_three_phase_fault
  COMMAND TransientSimulation WECC240.solver.json
  WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
