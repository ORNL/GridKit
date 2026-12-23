gridkit_example_add_file(${CMAKE_SOURCE_DIR}/cases/EMT/ReintegratePV/ReintegratePV.case.json)
gridkit_example_add_file(${CMAKE_SOURCE_DIR}/cases/EMT/ReintegratePV/ReintegratePV.state.json)
gridkit_example_add_file(ReintegratePV.solver.json)
add_subdirectory(reference)
