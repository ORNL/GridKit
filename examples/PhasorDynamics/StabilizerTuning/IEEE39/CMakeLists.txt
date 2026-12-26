gridkit_example_add_file(${CMAKE_SOURCE_DIR}/cases/PhasorDynamics/IEEE39/IEEE39.case.json)
gridkit_example_add_file(${CMAKE_SOURCE_DIR}/cases/PhasorDynamics/IEEE39/IEEE39.state.json)
gridkit_example_add_file(bus16.solver.json)
gridkit_example_add_file(bus21.solver.json)
gridkit_example_add_file(bus29.solver.json)

# One fault and a loose tolerance keep the test short
add_test(
  NAME StabilizerTuning_IEEE39
  COMMAND
    StabilizerTuning bus16.solver.json --solver-tolerance 1.0 --reference-objective 64.75
    --tolerance 0.02
  WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
