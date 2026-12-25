add_executable(test_emt_loadz runLoadZTests.cpp)
target_link_libraries(
  test_emt_loadz GridKit::emt_systemmodel GridKit::testing)
target_include_directories(
  test_emt_loadz
  PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

add_executable(test_emt_loadrlc runLoadRLCTests.cpp)
target_link_libraries(
  test_emt_loadrlc GridKit::emt_systemmodel GridKit::testing)
target_include_directories(
  test_emt_loadrlc
  PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

add_executable(test_emt_vectorfit runVectorFitTests.cpp)
target_link_libraries(
  test_emt_vectorfit GridKit::emt_systemmodel GridKit::testing)
target_include_directories(
  test_emt_vectorfit
  PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

add_executable(test_emt_line_lumped runLineLumpedTests.cpp)
target_link_libraries(
  test_emt_line_lumped GridKit::emt_systemmodel GridKit::testing)
target_include_directories(
  test_emt_line_lumped
  PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

add_executable(test_emt_line_distributed runLineDistributedTests.cpp)
target_link_libraries(
  test_emt_line_distributed GridKit::emt_systemmodel GridKit::testing)
target_include_directories(
  test_emt_line_distributed
  PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

add_executable(test_emt_voltage_source runVoltageSourceTests.cpp)
target_link_libraries(
  test_emt_voltage_source GridKit::emt_systemmodel GridKit::testing)
target_include_directories(
  test_emt_voltage_source
  PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

add_executable(test_emt_switch runSwitchTests.cpp)
target_link_libraries(
  test_emt_switch GridKit::emt_systemmodel GridKit::testing)
target_include_directories(
  test_emt_switch
  PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

add_executable(test_emt_system runSystemTests.cpp)
target_link_libraries(
  test_emt_system GridKit::emt_systemmodel GridKit::testing)
target_include_directories(
  test_emt_system
  PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

add_test(NAME EMTLoadZTest COMMAND test_emt_loadz)
add_test(NAME EMTLoadRLCTest COMMAND test_emt_loadrlc)
add_test(NAME EMTVectorFitTest COMMAND test_emt_vectorfit)
add_test(NAME EMTLineLumpedTest COMMAND test_emt_line_lumped)
add_test(NAME EMTLineDistributedTest COMMAND test_emt_line_distributed)
add_test(NAME EMTVoltageSourceTest COMMAND test_emt_voltage_source)
add_test(NAME EMTSwitchTest COMMAND test_emt_switch)
add_test(NAME EMTSystemTest COMMAND test_emt_system)

install(
  TARGETS test_emt_loadz
          test_emt_loadrlc
          test_emt_vectorfit
          test_emt_line_lumped
          test_emt_line_distributed
          test_emt_voltage_source
          test_emt_switch
          test_emt_system
  RUNTIME DESTINATION bin)

if(GRIDKIT_ENABLE_ENZYME)
  add_executable(test_emt_pll runPllTests.cpp)
  target_link_libraries(test_emt_pll GridKit::emt_systemmodel GridKit::testing)
  target_include_directories(test_emt_pll PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

  add_executable(test_emt_pmu runPmuTests.cpp)
  target_link_libraries(test_emt_pmu GridKit::emt_systemmodel GridKit::testing)
  target_include_directories(test_emt_pmu PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

  add_executable(test_emt_transformer runTransformerTests.cpp)
  target_link_libraries(test_emt_transformer GridKit::emt_systemmodel GridKit::testing)
  target_include_directories(test_emt_transformer
                             PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

  add_executable(test_emt_machine runMachineTests.cpp)
  target_link_libraries(test_emt_machine GridKit::emt_systemmodel GridKit::testing)
  target_include_directories(test_emt_machine
                             PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

  add_executable(test_emt_regca runRegcaTests.cpp)
  target_link_libraries(test_emt_regca GridKit::emt_systemmodel GridKit::testing)
  target_include_directories(test_emt_regca
                             PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

  add_executable(test_emt_governor runGovernorTests.cpp)
  target_link_libraries(test_emt_governor GridKit::emt_systemmodel GridKit::testing)
  target_include_directories(test_emt_governor
                             PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

  add_executable(test_emt_exciter runExciterTests.cpp)
  target_link_libraries(test_emt_exciter GridKit::emt_systemmodel GridKit::testing)
  target_include_directories(test_emt_exciter
                             PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

  add_executable(test_emt_stabilizer runStabilizerTests.cpp)
  target_link_libraries(test_emt_stabilizer GridKit::emt_systemmodel GridKit::testing)
  target_include_directories(test_emt_stabilizer
                             PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

  add_executable(test_emt_renewable_control runRenewableControlTests.cpp)
  target_link_libraries(test_emt_renewable_control GridKit::emt_systemmodel GridKit::testing)
  target_include_directories(test_emt_renewable_control
                             PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

  add_executable(test_emt_controller_system runControllerSystemTests.cpp)
  target_link_libraries(test_emt_controller_system GridKit::emt_systemmodel GridKit::testing)
  target_include_directories(test_emt_controller_system
                             PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

  add_executable(test_emt_bridge runBridgeTests.cpp)
  target_link_libraries(test_emt_bridge GridKit::emt_systemmodel GridKit::testing)
  target_include_directories(test_emt_bridge
                             PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

  add_executable(test_emt_dcdc runDcDcTests.cpp)
  target_link_libraries(test_emt_dcdc GridKit::emt_systemmodel GridKit::testing)
  target_include_directories(test_emt_dcdc PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

  add_executable(test_emt_dc_source runDcSourceTests.cpp)
  target_link_libraries(test_emt_dc_source GridKit::emt_systemmodel GridKit::testing)
  target_include_directories(test_emt_dc_source
                             PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

  add_executable(test_emt_loadpq runLoadPQTests.cpp)
  target_link_libraries(test_emt_loadpq GridKit::emt_systemmodel GridKit::testing)
  target_include_directories(test_emt_loadpq
                             PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

  add_executable(test_emt_mmc_average runMmcAverageTests.cpp)
  target_link_libraries(test_emt_mmc_average GridKit::emt_systemmodel GridKit::testing)
  target_include_directories(test_emt_mmc_average
                             PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

  add_executable(test_emt_mmc runMmcTests.cpp)
  target_link_libraries(test_emt_mmc GridKit::emt_systemmodel GridKit::testing)
  target_include_directories(test_emt_mmc PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

  add_executable(test_emt_converter_control runConverterControlTests.cpp)
  target_link_libraries(test_emt_converter_control GridKit::emt_systemmodel GridKit::testing)
  target_include_directories(test_emt_converter_control
                             PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

  add_test(NAME EMTPllTest COMMAND test_emt_pll)
  add_test(NAME EMTPmuTest COMMAND test_emt_pmu)
  add_test(NAME EMTTransformerTest COMMAND test_emt_transformer)
  add_test(NAME EMTMachineTest COMMAND test_emt_machine)
  add_test(NAME EMTRegcaTest COMMAND test_emt_regca)
  add_test(NAME EMTGovernorTest COMMAND test_emt_governor)
  add_test(NAME EMTExciterTest COMMAND test_emt_exciter)
  add_test(NAME EMTStabilizerTest COMMAND test_emt_stabilizer)
  add_test(NAME EMTRenewableControlTest COMMAND test_emt_renewable_control)
  add_test(NAME EMTControllerSystemTest COMMAND test_emt_controller_system)
  add_test(NAME EMTBridgeTest COMMAND test_emt_bridge)
  add_test(NAME EMTDcDcTest COMMAND test_emt_dcdc)
  add_test(NAME EMTDcSourceTest COMMAND test_emt_dc_source)
  add_test(NAME EMTLoadPQTest COMMAND test_emt_loadpq)
  add_test(NAME EMTMmcAverageTest COMMAND test_emt_mmc_average)
  add_test(NAME EMTMmcTest COMMAND test_emt_mmc)
  add_test(NAME EMTConverterControlTest COMMAND test_emt_converter_control)

  install(
    TARGETS test_emt_pll
            test_emt_pmu
            test_emt_transformer
            test_emt_machine
            test_emt_regca
            test_emt_governor
            test_emt_exciter
            test_emt_stabilizer
            test_emt_renewable_control
            test_emt_controller_system
            test_emt_bridge
            test_emt_dcdc
            test_emt_dc_source
            test_emt_loadpq
            test_emt_mmc_average
            test_emt_mmc
            test_emt_converter_control
    RUNTIME DESTINATION bin)
endif()
