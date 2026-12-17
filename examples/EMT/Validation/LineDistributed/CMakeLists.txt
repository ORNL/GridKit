function(line_validation group)
  set(cases ${ARGN})
  foreach(case IN LISTS cases)
    gridkit_example_add_file(
      ${CMAKE_SOURCE_DIR}/cases/EMT/LineDistributed/${group}/${case}.case.json)
    gridkit_example_add_file(
      ${CMAKE_SOURCE_DIR}/cases/EMT/LineDistributed/${group}/${case}.state.json)
    gridkit_example_add_file(${case}.solver.json)

    add_test(
      NAME EMT_LineDistributed_${case}_validation
      COMMAND TransientSimulation ${case}.solver.json
      WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
  endforeach()
  add_subdirectory(reference)
endfunction()

add_subdirectory(Bergeron)
add_subdirectory(Lumped)
add_subdirectory(Pulse)
add_subdirectory(Propagation)
add_subdirectory(Coupling)
add_subdirectory(Surge)
add_subdirectory(Junction)
add_subdirectory(Energization)
add_subdirectory(Fault)
