if(TARGET SUNDIALS::idas)
  add_executable(test_emt_integration runEMTIntegrationTests.cpp)
  target_link_libraries(test_emt_integration PRIVATE GridKit::emt_systemmodel GridKit::solvers_dyn
                                                     GridKit::testing)

  add_test(NAME EMTIntegrationTest COMMAND test_emt_integration)

  install(TARGETS test_emt_integration)
endif()
