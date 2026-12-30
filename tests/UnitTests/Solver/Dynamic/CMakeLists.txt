#

if(TARGET SUNDIALS::idas)
  add_executable(test_ida runIdaTests.cpp)
  target_link_libraries(test_ida GridKit::solvers_dyn GridKit::testing)

  add_test(NAME IDATest COMMAND $<TARGET_FILE:test_ida>)

  install(TARGETS test_ida RUNTIME DESTINATION bin)
endif()

if(GRIDKIT_ENABLE_SUNDIALS_SPARSE)
  add_executable(test_block_klu runBlockKluTests.cpp)
  target_link_libraries(test_block_klu GridKit::solvers_dyn GridKit::testing)
  add_test(NAME BlockKluTest COMMAND $<TARGET_FILE:test_block_klu>)
endif()

if(GRIDKIT_ENABLE_SUNDIALS_PARTITIONED_DAE)
  add_executable(test_partitioned runPartitionedTests.cpp)
  target_link_libraries(test_partitioned GridKit::solvers_partitioned GridKit::testing)
  add_test(NAME PartitionedTest COMMAND $<TARGET_FILE:test_partitioned>)

  install(TARGETS test_partitioned RUNTIME DESTINATION bin)
endif()

if(GRIDKIT_ENABLE_RESOLVE)
  add_executable(test_rosenbrock runRosenbrockTests.cpp)
  target_link_libraries(
    test_rosenbrock
    GridKit::rosenbrock
    GridKit::testing
    GridKit::adaptive_step
    GridKit::fixed_step
    GridKit::inf_norm
    GridKit::resolve_system_solver
    ReSolve::ReSolve)
  add_test(NAME RosenbrockTest COMMAND $<TARGET_FILE:test_rosenbrock>)

  install(TARGETS test_rosenbrock RUNTIME DESTINATION bin)
endif()

if(GRIDKIT_ENABLE_MPI)
  add_executable(test_exchange runExchangeTests.cpp)
  target_link_libraries(test_exchange PRIVATE GridKit::parallel)
  add_test(
    NAME ExchangeTest
    COMMAND
      ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
      $<TARGET_FILE:test_exchange> ${MPIEXEC_POSTFLAGS})
  set_tests_properties(
    ExchangeTest
    PROPERTIES PROCESSORS
               2
               TIMEOUT
               30)
endif()
