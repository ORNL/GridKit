if(TARGET SUNDIALS::idas)
  add_executable(test_emt_integration runEMTIntegrationTests.cpp)
  target_link_libraries(test_emt_integration PRIVATE GridKit::emt_systemmodel GridKit::solvers_dyn
                                                     GridKit::testing)
  target_include_directories(test_emt_integration
                             PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

  add_test(NAME EMTIntegrationTest COMMAND test_emt_integration)

  install(TARGETS test_emt_integration)
endif()
