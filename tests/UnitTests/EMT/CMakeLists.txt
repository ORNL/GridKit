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

add_executable(test_emt_vector_fit runVectorFitTests.cpp)
target_link_libraries(
  test_emt_vector_fit GridKit::emt_systemmodel GridKit::testing)
target_include_directories(
  test_emt_vector_fit
  PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

add_executable(test_emt_voltage_source runVoltageSourceTests.cpp)
target_link_libraries(
  test_emt_voltage_source GridKit::emt_systemmodel GridKit::testing)
target_include_directories(
  test_emt_voltage_source
  PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

add_executable(test_emt_line_lumped runLineLumpedTests.cpp)
target_link_libraries(
  test_emt_line_lumped GridKit::emt_systemmodel GridKit::testing)
target_include_directories(
  test_emt_line_lumped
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
add_test(NAME EMTVectorFitTest COMMAND test_emt_vector_fit)
add_test(NAME EMTVoltageSourceTest COMMAND test_emt_voltage_source)
add_test(NAME EMTLineLumpedTest COMMAND test_emt_line_lumped)
add_test(NAME EMTSwitchTest COMMAND test_emt_switch)
add_test(NAME EMTSystemTest COMMAND test_emt_system)

install(
  TARGETS test_emt_loadz
          test_emt_loadrlc
          test_emt_vector_fit
          test_emt_voltage_source
          test_emt_line_lumped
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

  add_executable(test_emt_park runParkTests.cpp)
  target_link_libraries(test_emt_park GridKit::emt_systemmodel GridKit::testing)
  target_include_directories(test_emt_park PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

  add_executable(test_emt_regca runRegcaTests.cpp)
  target_link_libraries(test_emt_regca GridKit::emt_systemmodel GridKit::testing)
  target_include_directories(test_emt_regca
                             PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

  add_test(NAME EMTPllTest COMMAND test_emt_pll)
  add_test(NAME EMTPmuTest COMMAND test_emt_pmu)
  add_test(NAME EMTTransformerTest COMMAND test_emt_transformer)
  add_test(NAME EMTMachineTest COMMAND test_emt_machine)
  add_test(NAME EMTParkTest COMMAND test_emt_park)
  add_test(NAME EMTRegcaTest COMMAND test_emt_regca)

  install(
    TARGETS test_emt_pll
            test_emt_pmu
            test_emt_transformer
            test_emt_machine
            test_emt_park
            test_emt_regca
    RUNTIME DESTINATION bin)
endif()
