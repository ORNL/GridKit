if(TARGET SUNDIALS::idas)
  add_executable(test_emt_integration runEMTIntegrationTests.cpp)
  target_link_libraries(test_emt_integration PRIVATE GridKit::emt_systemmodel GridKit::solvers_dyn
                                                     GridKit::testing)
  target_include_directories(test_emt_integration
                             PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

  add_test(NAME EMTIntegrationTest COMMAND test_emt_integration)

  install(TARGETS test_emt_integration)
endif()

if(GRIDKIT_ENABLE_MPI AND TARGET TransientSimulation)
  add_test(
    NAME EMTDistributedTest
    COMMAND
      ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
      $<TARGET_FILE:TransientSimulation> ${MPIEXEC_POSTFLAGS}
      ${CMAKE_CURRENT_SOURCE_DIR}/Distributed/solver.json)
  set_tests_properties(
    EMTDistributedTest
    PROPERTIES PROCESSORS
               2
               TIMEOUT
               30)
endif()

if(TARGET PartitionTexasTD)
  add_test(
    NAME EMTPartitionTest
    COMMAND
      ${CMAKE_COMMAND} -Dprogram=$<TARGET_FILE:PartitionTexasTD> -P
      ${CMAKE_CURRENT_SOURCE_DIR}/PartitionTexasTD.cmake)
endif()
