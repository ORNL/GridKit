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

add_test(NAME EMTLineLumpedTest COMMAND test_emt_line_lumped)
add_test(NAME EMTLoadRLCTest COMMAND test_emt_loadrlc)
add_test(NAME EMTLoadZTest COMMAND test_emt_loadz)
add_test(NAME EMTSwitchTest COMMAND test_emt_switch)
add_test(NAME EMTVectorFitTest COMMAND test_emt_vectorfit)
add_test(NAME EMTVoltageSourceTest COMMAND test_emt_voltage_source)
add_test(NAME EMTSystemTest COMMAND test_emt_system)

install(
  TARGETS test_emt_line_lumped
          test_emt_loadrlc
          test_emt_loadz
          test_emt_switch
          test_emt_vectorfit
          test_emt_voltage_source
          test_emt_system
  RUNTIME DESTINATION bin)

if(GRIDKIT_ENABLE_ENZYME)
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

  add_executable(test_emt_machine runMachineTests.cpp)
  target_link_libraries(test_emt_machine GridKit::emt_systemmodel GridKit::testing)
  target_include_directories(test_emt_machine
                             PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

  add_executable(test_emt_pll runPllTests.cpp)
  target_link_libraries(test_emt_pll GridKit::emt_systemmodel GridKit::testing)
  target_include_directories(test_emt_pll PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

  add_executable(test_emt_pmu runPmuTests.cpp)
  target_link_libraries(test_emt_pmu GridKit::emt_systemmodel GridKit::testing)
  target_include_directories(test_emt_pmu PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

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
  add_test(NAME EMTMachineTest COMMAND test_emt_machine)
  add_test(NAME EMTPllTest COMMAND test_emt_pll)
  add_test(NAME EMTPmuTest COMMAND test_emt_pmu)
  add_test(NAME EMTReecaTest COMMAND test_emt_reeca)
  add_test(NAME EMTReecbTest COMMAND test_emt_reecb)
  add_test(NAME EMTRegcaTest COMMAND test_emt_regca)
  add_test(NAME EMTRepcaTest COMMAND test_emt_repca)
  add_test(NAME EMTSexsPtiTest COMMAND test_emt_sexspti)
  add_test(NAME EMTTgov1Test COMMAND test_emt_tgov1)
  add_test(NAME EMTTransformerTest COMMAND test_emt_transformer)

  install(
    TARGETS test_emt_esdc1a
            test_emt_esst1a
            test_emt_esst4b
            test_emt_exst1pti
            test_emt_gastpti
            test_emt_ggov1
            test_emt_hygov
            test_emt_ieeeg1
            test_emt_ieeest
            test_emt_ieeet1
            test_emt_machine
            test_emt_pll
            test_emt_pmu
            test_emt_reeca
            test_emt_reecb
            test_emt_regca
            test_emt_repca
            test_emt_sexspti
            test_emt_tgov1
            test_emt_transformer
    RUNTIME DESTINATION bin)
endif()
