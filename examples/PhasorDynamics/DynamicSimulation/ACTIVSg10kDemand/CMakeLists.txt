gridkit_example_add_file(${CMAKE_SOURCE_DIR}/cases/PhasorDynamics/ACTIVSg10k/ACTIVSg10k.case.json)
gridkit_example_add_file(${CMAKE_SOURCE_DIR}/cases/PhasorDynamics/ACTIVSg10k/ACTIVSg10k.state.json)

foreach(
  demand IN
  ITEMS 080
        090
        100
        110
        120)
  gridkit_example_add_file(ACTIVSg10k.${demand}.solver.json)
endforeach()
