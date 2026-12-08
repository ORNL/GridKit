gridkit_example_add_file(${CMAKE_SOURCE_DIR}/cases/PhasorDynamics/WECC240/WECC240.case.json)
gridkit_example_add_file(${CMAKE_SOURCE_DIR}/cases/PhasorDynamics/WECC240/WECC240.state.json)
gridkit_example_add_file(WECC240.solver.json)
gridkit_example_add_file(WECC240.partition.json)

add_test(
  NAME WECC240_partitioned
  COMMAND DynamicSimulation WECC240.solver.json
  WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})

# The fault study needs consistent restarts, which need KLU and Enzyme Jacobians
if(GRIDKIT_ENABLE_SUNDIALS_PARTITIONED_DAE
   AND GRIDKIT_ENABLE_SUNDIALS_SPARSE
   AND GRIDKIT_ENABLE_ENZYME)
  gridkit_example_add_file(WECC240.integrator.solver.json)
  add_test(
    NAME WECC240_partitioned_integrator
    COMMAND PartitionedDynamicSimulation WECC240.integrator.solver.json
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
endif()
