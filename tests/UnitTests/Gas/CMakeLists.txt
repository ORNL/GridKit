add_executable(test_gas runGasTests.cpp)
target_link_libraries(
  test_gas
  PRIVATE GridKit::phasor_dynamics_components GridKit::testing)
add_test(NAME GasModelTest COMMAND test_gas)
install(TARGETS test_gas)
