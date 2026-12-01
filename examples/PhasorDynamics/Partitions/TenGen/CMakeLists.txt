gridkit_example_add_file(TenGen.case.json)
gridkit_example_add_file(TenGen.state.json)
gridkit_example_add_file(TenGen.partition.json)
gridkit_example_add_file(TenGen.solver.json)

add_test(
  NAME TenGen_partitioned
  COMMAND DynamicSimulation TenGen.solver.json
  WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})

# The fault study needs consistent restarts, which need KLU and Enzyme Jacobians
if(GRIDKIT_ENABLE_SUNDIALS_PARTITIONED_DAE
   AND GRIDKIT_ENABLE_SUNDIALS_SPARSE
   AND GRIDKIT_ENABLE_ENZYME)
  gridkit_example_add_file(TenGen.integrator.solver.json)
  add_test(
    NAME TenGen_partitioned_integrator
    COMMAND PartitionedDynamicSimulation TenGen.integrator.solver.json
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
endif()
