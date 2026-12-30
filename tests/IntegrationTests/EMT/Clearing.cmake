# Run the example solver against the small two-rank fixture in place.
function(add_clearing_test name config)
  set(solver "${CMAKE_CURRENT_BINARY_DIR}/${name}.solver.json")
  file(WRITE "${solver}" "${config}")
  add_test(
    NAME ${name}
    COMMAND
      ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
      $<TARGET_FILE:TransientSimulation> ${MPIEXEC_POSTFLAGS} "${solver}")
  set_tests_properties(
    ${name}
    PROPERTIES PROCESSORS
               2
               TIMEOUT
               60)
endfunction()

file(READ "${PROJECT_SOURCE_DIR}/examples/EMT/TexasTD/TexasTD.solver.json" clearing)
string(
  JSON
  clearing
  SET
  "${clearing}"
  partition_file
  "\"${CMAKE_CURRENT_SOURCE_DIR}/Distributed/Clearing/parts.json\"")
add_clearing_test(EMTDistributedClearingTest "${clearing}")

# A valid window before any command must fail, even if the solver reaches tmax.
string(
  JSON
  early
  SET
  "${clearing}"
  expected_openings
  0
  earliest
  0)
string(
  JSON
  early
  SET
  "${early}"
  expected_openings
  0
  latest
  0.0001)
add_clearing_test(EMTDistributedClearingWindowTest "${early}")
set_tests_properties(EMTDistributedClearingWindowTest PROPERTIES WILL_FAIL TRUE)
