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
  # The load reflects half of each incident wave. The two modes carry a quarter
  # and three quarters of the step and return to the source at three times.
  set(reflection "${CMAKE_CURRENT_SOURCE_DIR}/Distributed/Reflection")
  add_test(
    NAME EMTDistributedReflectionTest
    COMMAND
      ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
      $<TARGET_FILE:TransientSimulation> ${MPIEXEC_POSTFLAGS} "${reflection}/solver.json")
  set_tests_properties(
    EMTDistributedReflectionTest
    PROPERTIES PROCESSORS
               2
               TIMEOUT
               30
               FIXTURES_SETUP
               reflection_csv)

  if(GRIDKIT_ENABLE_SUNDIALS_SPARSE)
    # Run the unmodified example with a small case beside the solver file.
    set(clearing "${CMAKE_CURRENT_BINARY_DIR}/Clearing")
    configure_file("${PROJECT_SOURCE_DIR}/examples/EMT/TexasTD/TexasTD.solver.json"
                   "${clearing}/TexasTD.solver.json" COPYONLY)
    foreach(
      input
      parts.json
      network.case.json
      network.state.json
      lines.case.json
      lines.state.json)
      configure_file("Distributed/Clearing/${input}" "${clearing}/${input}" COPYONLY)
    endforeach()

    set(clearing_command
        ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
        $<TARGET_FILE:TransientSimulation> ${MPIEXEC_POSTFLAGS} "${clearing}/TexasTD.solver.json")
    add_test(
      NAME EMTDistributedClearingTest
      COMMAND
        ${CMAKE_COMMAND} "-Dcommand=${clearing_command}" -P
        "${CMAKE_CURRENT_SOURCE_DIR}/Clearing.cmake")
    set_tests_properties(
      EMTDistributedClearingTest
      PROPERTIES PROCESSORS
                 2
                 TIMEOUT
                 60)
  endif()

  if(TARGET ExtractMonitor)
    file(READ "${reflection}/solver.json" config)
    string(
      JSON
      config
      REMOVE
      "${config}"
      reference_file)
    string(
      JSON
      config
      SET
      "${config}"
      partition_file
      "\"${reflection}/parts.json\"")
    string(
      JSON
      config
      SET
      "${config}"
      output_format
      "\"binary\"")
    string(
      JSON
      config
      SET
      "${config}"
      output_file
      "\"reflection.bin\"")
    file(WRITE "${CMAKE_CURRENT_BINARY_DIR}/binary.json" "${config}")
    add_test(
      NAME EMTDistributedMonitorTest
      COMMAND
        ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
        $<TARGET_FILE:TransientSimulation> ${MPIEXEC_POSTFLAGS} binary.json)
    set_tests_properties(
      EMTDistributedMonitorTest
      PROPERTIES PROCESSORS
                 2
                 TIMEOUT
                 30
                 FIXTURES_SETUP
                 reflection_bin)
    add_test(
      NAME EMTExtractMonitorTest
      COMMAND
        ${CMAKE_COMMAND} -Dprogram=$<TARGET_FILE:ExtractMonitor> -P
        ${CMAKE_CURRENT_SOURCE_DIR}/ExtractMonitor.cmake)
    set_tests_properties(EMTExtractMonitorTest PROPERTIES FIXTURES_REQUIRED
                                                          "reflection_csv;reflection_bin")
  endif()
endif()

if(TARGET PartitionTexasTD)
  add_test(
    NAME EMTPartitionTest
    COMMAND
      ${CMAKE_COMMAND} -Dprogram=$<TARGET_FILE:PartitionTexasTD> -P
      ${CMAKE_CURRENT_SOURCE_DIR}/PartitionTexasTD.cmake)
endif()
