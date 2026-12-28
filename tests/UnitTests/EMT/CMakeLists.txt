add_executable(test_emt_delay runDelayTests.cpp)
target_link_libraries(
  test_emt_delay GridKit::emt_systemmodel GridKit::testing)
target_include_directories(
  test_emt_delay
  PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

add_executable(test_emt_line_distributed runLineDistributedTests.cpp)
target_link_libraries(
  test_emt_line_distributed GridKit::emt_systemmodel GridKit::testing)
target_include_directories(
  test_emt_line_distributed
  PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

add_executable(test_emt_line_lumped runLineLumpedTests.cpp)
target_link_libraries(
  test_emt_line_lumped GridKit::emt_systemmodel GridKit::testing)
target_include_directories(
  test_emt_line_lumped
  PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

add_executable(test_emt_loadrlc runLoadRLCTests.cpp)
target_link_libraries(
  test_emt_loadrlc GridKit::emt_systemmodel GridKit::testing)
target_include_directories(
  test_emt_loadrlc
  PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

add_executable(test_emt_loadz runLoadZTests.cpp)
target_link_libraries(
  test_emt_loadz GridKit::emt_systemmodel GridKit::testing)
target_include_directories(
  test_emt_loadz
  PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

add_executable(test_emt_mmc runMmcTests.cpp)
target_link_libraries(
  test_emt_mmc GridKit::emt_systemmodel GridKit::testing)
target_include_directories(
  test_emt_mmc
  PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

add_executable(test_emt_pwm runPwmTests.cpp)
target_link_libraries(
  test_emt_pwm GridKit::emt_systemmodel GridKit::testing)
target_include_directories(
  test_emt_pwm
  PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

add_executable(test_emt_switch runSwitchTests.cpp)
target_link_libraries(
  test_emt_switch GridKit::emt_systemmodel GridKit::testing)
target_include_directories(
  test_emt_switch
  PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

add_executable(test_emt_vectorfit runVectorFitTests.cpp)
target_link_libraries(
  test_emt_vectorfit GridKit::emt_systemmodel GridKit::testing)
target_include_directories(
  test_emt_vectorfit
  PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

add_executable(test_emt_voltage_source runVoltageSourceTests.cpp)
target_link_libraries(
  test_emt_voltage_source GridKit::emt_systemmodel GridKit::testing)
target_include_directories(
  test_emt_voltage_source
  PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

add_executable(test_emt_system runSystemTests.cpp)
target_link_libraries(
  test_emt_system GridKit::emt_systemmodel GridKit::testing)
target_include_directories(
  test_emt_system
  PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

add_test(NAME EMTDelayTest COMMAND test_emt_delay)
add_test(NAME EMTLineDistributedTest COMMAND test_emt_line_distributed)
add_test(NAME EMTLineLumpedTest COMMAND test_emt_line_lumped)
add_test(NAME EMTLoadRLCTest COMMAND test_emt_loadrlc)
add_test(NAME EMTLoadZTest COMMAND test_emt_loadz)
add_test(NAME EMTMmcTest COMMAND test_emt_mmc)
add_test(NAME EMTPwmTest COMMAND test_emt_pwm)
add_test(NAME EMTSwitchTest COMMAND test_emt_switch)
add_test(NAME EMTVectorFitTest COMMAND test_emt_vectorfit)
add_test(NAME EMTVoltageSourceTest COMMAND test_emt_voltage_source)
add_test(NAME EMTSystemTest COMMAND test_emt_system)

install(
  TARGETS test_emt_delay
          test_emt_line_distributed
          test_emt_line_lumped
          test_emt_loadrlc
          test_emt_loadz
          test_emt_mmc
          test_emt_pwm
          test_emt_switch
          test_emt_vectorfit
          test_emt_voltage_source
          test_emt_system
  RUNTIME DESTINATION bin)

if(GRIDKIT_ENABLE_ENZYME)
  add_executable(test_emt_battery runBatteryTests.cpp)
  target_link_libraries(test_emt_battery GridKit::emt_systemmodel GridKit::testing)
  target_include_directories(test_emt_battery
                             PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

  add_executable(test_emt_bridge runBridgeTests.cpp)
  target_link_libraries(test_emt_bridge GridKit::emt_systemmodel GridKit::testing)
  target_include_directories(test_emt_bridge
                             PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

  add_executable(test_emt_current_control runCurrentControlTests.cpp)
  target_link_libraries(test_emt_current_control GridKit::emt_systemmodel GridKit::testing)
  target_include_directories(test_emt_current_control
                             PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

  add_executable(test_emt_dcdc runDcDcTests.cpp)
  target_link_libraries(test_emt_dcdc GridKit::emt_systemmodel GridKit::testing)
  target_include_directories(test_emt_dcdc PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

  add_executable(test_emt_dc_link_control runDcLinkControlTests.cpp)
  target_link_libraries(test_emt_dc_link_control GridKit::emt_systemmodel GridKit::testing)
  target_include_directories(test_emt_dc_link_control
                             PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

  add_executable(test_emt_dc_power_control runDcPowerControlTests.cpp)
  target_link_libraries(test_emt_dc_power_control GridKit::emt_systemmodel GridKit::testing)
  target_include_directories(test_emt_dc_power_control
                             PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

  add_executable(test_emt_esdc1a runEsdc1aTests.cpp)
  target_link_libraries(test_emt_esdc1a GridKit::emt_systemmodel GridKit::testing)
  target_include_directories(test_emt_esdc1a
                             PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

  add_executable(test_emt_esst1a runEsst1aTests.cpp)
  target_link_libraries(test_emt_esst1a GridKit::emt_systemmodel GridKit::testing)
  target_include_directories(test_emt_esst1a
                             PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

  add_executable(test_emt_esst4b runEsst4bTests.cpp)
  target_link_libraries(test_emt_esst4b GridKit::emt_systemmodel GridKit::testing)
  target_include_directories(test_emt_esst4b
                             PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

  add_executable(test_emt_exst1pti runExst1PtiTests.cpp)
  target_link_libraries(test_emt_exst1pti GridKit::emt_systemmodel GridKit::testing)
  target_include_directories(test_emt_exst1pti
                             PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

  add_executable(test_emt_gastpti runGastPtiTests.cpp)
  target_link_libraries(test_emt_gastpti GridKit::emt_systemmodel GridKit::testing)
  target_include_directories(test_emt_gastpti
                             PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

  add_executable(test_emt_ggov1 runGgov1Tests.cpp)
  target_link_libraries(test_emt_ggov1 GridKit::emt_systemmodel GridKit::testing)
  target_include_directories(test_emt_ggov1
                             PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

  add_executable(test_emt_hygov runHygovTests.cpp)
  target_link_libraries(test_emt_hygov GridKit::emt_systemmodel GridKit::testing)
  target_include_directories(test_emt_hygov
                             PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

  add_executable(test_emt_ieeeg1 runIeeeg1Tests.cpp)
  target_link_libraries(test_emt_ieeeg1 GridKit::emt_systemmodel GridKit::testing)
  target_include_directories(test_emt_ieeeg1
                             PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

  add_executable(test_emt_ieeest runIeeestTests.cpp)
  target_link_libraries(test_emt_ieeest GridKit::emt_systemmodel GridKit::testing)
  target_include_directories(test_emt_ieeest
                             PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

  add_executable(test_emt_ieeet1 runIeeet1Tests.cpp)
  target_link_libraries(test_emt_ieeet1 GridKit::emt_systemmodel GridKit::testing)
  target_include_directories(test_emt_ieeet1
                             PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

  add_executable(test_emt_loadpq runLoadPQTests.cpp)
  target_link_libraries(test_emt_loadpq GridKit::emt_systemmodel GridKit::testing)
  target_include_directories(test_emt_loadpq
                             PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

  add_executable(test_emt_machine runMachineTests.cpp)
  target_link_libraries(test_emt_machine GridKit::emt_systemmodel GridKit::testing)
  target_include_directories(test_emt_machine
                             PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

  add_executable(test_emt_mmc_average runMmcAverageTests.cpp)
  target_link_libraries(test_emt_mmc_average GridKit::emt_systemmodel GridKit::testing)
  target_include_directories(test_emt_mmc_average
                             PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

  add_executable(test_emt_mmc_control runMmcControlTests.cpp)
  target_link_libraries(test_emt_mmc_control GridKit::emt_systemmodel GridKit::testing)
  target_include_directories(test_emt_mmc_control
                             PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

  add_executable(test_emt_mppt runMpptTests.cpp)
  target_link_libraries(test_emt_mppt GridKit::emt_systemmodel GridKit::testing)
  target_include_directories(test_emt_mppt PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

  add_executable(test_emt_pll runPllTests.cpp)
  target_link_libraries(test_emt_pll GridKit::emt_systemmodel GridKit::testing)
  target_include_directories(test_emt_pll PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

  add_executable(test_emt_pmu runPmuTests.cpp)
  target_link_libraries(test_emt_pmu GridKit::emt_systemmodel GridKit::testing)
  target_include_directories(test_emt_pmu PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

  add_executable(test_emt_pv_array runPvArrayTests.cpp)
  target_link_libraries(test_emt_pv_array GridKit::emt_systemmodel GridKit::testing)
  target_include_directories(test_emt_pv_array
                             PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

  add_executable(test_emt_reeca runReecaTests.cpp)
  target_link_libraries(test_emt_reeca GridKit::emt_systemmodel GridKit::testing)
  target_include_directories(test_emt_reeca
                             PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

  add_executable(test_emt_reecb runReecbTests.cpp)
  target_link_libraries(test_emt_reecb GridKit::emt_systemmodel GridKit::testing)
  target_include_directories(test_emt_reecb
                             PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

  add_executable(test_emt_regca runRegcaTests.cpp)
  target_link_libraries(test_emt_regca GridKit::emt_systemmodel GridKit::testing)
  target_include_directories(test_emt_regca
                             PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

  add_executable(test_emt_repca runRepcaTests.cpp)
  target_link_libraries(test_emt_repca GridKit::emt_systemmodel GridKit::testing)
  target_include_directories(test_emt_repca
                             PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

  add_executable(test_emt_sexspti runSexsPtiTests.cpp)
  target_link_libraries(test_emt_sexspti GridKit::emt_systemmodel GridKit::testing)
  target_include_directories(test_emt_sexspti
                             PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

  add_executable(test_emt_tgov1 runTgov1Tests.cpp)
  target_link_libraries(test_emt_tgov1 GridKit::emt_systemmodel GridKit::testing)
  target_include_directories(test_emt_tgov1
                             PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

  add_executable(test_emt_transformer runTransformerTests.cpp)
  target_link_libraries(test_emt_transformer GridKit::emt_systemmodel GridKit::testing)
  target_include_directories(test_emt_transformer
                             PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

  add_test(NAME EMTBatteryTest COMMAND test_emt_battery)
  add_test(NAME EMTBridgeTest COMMAND test_emt_bridge)
  add_test(NAME EMTCurrentControlTest COMMAND test_emt_current_control)
  add_test(NAME EMTDcDcTest COMMAND test_emt_dcdc)
  add_test(NAME EMTDcLinkControlTest COMMAND test_emt_dc_link_control)
  add_test(NAME EMTDcPowerControlTest COMMAND test_emt_dc_power_control)
  add_test(NAME EMTEsdc1aTest COMMAND test_emt_esdc1a)
  add_test(NAME EMTEsst1aTest COMMAND test_emt_esst1a)
  add_test(NAME EMTEsst4bTest COMMAND test_emt_esst4b)
  add_test(NAME EMTExst1PtiTest COMMAND test_emt_exst1pti)
  add_test(NAME EMTGastPtiTest COMMAND test_emt_gastpti)
  add_test(NAME EMTGgov1Test COMMAND test_emt_ggov1)
  add_test(NAME EMTHygovTest COMMAND test_emt_hygov)
  add_test(NAME EMTIeeeg1Test COMMAND test_emt_ieeeg1)
  add_test(NAME EMTIeeestTest COMMAND test_emt_ieeest)
  add_test(NAME EMTIeeet1Test COMMAND test_emt_ieeet1)
  add_test(NAME EMTLoadPQTest COMMAND test_emt_loadpq)
  add_test(NAME EMTMachineTest COMMAND test_emt_machine)
  add_test(NAME EMTMmcAverageTest COMMAND test_emt_mmc_average)
  add_test(NAME EMTMmcControlTest COMMAND test_emt_mmc_control)
  add_test(NAME EMTMpptTest COMMAND test_emt_mppt)
  add_test(NAME EMTPllTest COMMAND test_emt_pll)
  add_test(NAME EMTPmuTest COMMAND test_emt_pmu)
  add_test(NAME EMTPvArrayTest COMMAND test_emt_pv_array)
  add_test(NAME EMTReecaTest COMMAND test_emt_reeca)
  add_test(NAME EMTReecbTest COMMAND test_emt_reecb)
  add_test(NAME EMTRegcaTest COMMAND test_emt_regca)
  add_test(NAME EMTRepcaTest COMMAND test_emt_repca)
  add_test(NAME EMTSexsPtiTest COMMAND test_emt_sexspti)
  add_test(NAME EMTTgov1Test COMMAND test_emt_tgov1)
  add_test(NAME EMTTransformerTest COMMAND test_emt_transformer)

  install(
    TARGETS test_emt_battery
            test_emt_bridge
            test_emt_current_control
            test_emt_dcdc
            test_emt_dc_link_control
            test_emt_dc_power_control
            test_emt_esdc1a
            test_emt_esst1a
            test_emt_esst4b
            test_emt_exst1pti
            test_emt_gastpti
            test_emt_ggov1
            test_emt_hygov
            test_emt_ieeeg1
            test_emt_ieeest
            test_emt_ieeet1
            test_emt_loadpq
            test_emt_machine
            test_emt_mmc_average
            test_emt_mmc_control
            test_emt_mppt
            test_emt_pll
            test_emt_pmu
            test_emt_pv_array
            test_emt_reeca
            test_emt_reecb
            test_emt_regca
            test_emt_repca
            test_emt_sexspti
            test_emt_tgov1
            test_emt_transformer
    RUNTIME DESTINATION bin)
endif()
