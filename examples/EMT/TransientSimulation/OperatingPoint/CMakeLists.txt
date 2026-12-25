gridkit_example_add_file(${CMAKE_SOURCE_DIR}/cases/EMT/MARSReduced/MARSReduced.case.json)
gridkit_example_add_file(${CMAKE_SOURCE_DIR}/cases/EMT/MARSReduced/MARSReduced.state.json)
gridkit_example_add_file(MARSReduced.solver.json)
gridkit_example_add_file(${CMAKE_SOURCE_DIR}/cases/EMT/ReintegratePV/ReintegratePV.case.json)
gridkit_example_add_file(${CMAKE_SOURCE_DIR}/cases/EMT/ReintegratePV/ReintegratePV.state.json)
gridkit_example_add_file(ReintegratePV.solver.json)

add_test(
  NAME EMT_MARSReduced_operating_point
  COMMAND TransientSimulation MARSReduced.solver.json
  WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})

add_test(
  NAME EMT_ReintegratePV_operating_point
  COMMAND TransientSimulation ReintegratePV.solver.json
  WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
