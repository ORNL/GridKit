add_executable(test_gas runGasTests.cpp)
target_link_libraries(
  test_gas
  PRIVATE GridKit::gas_compressor
          GridKit::gas_injection
          GridKit::gas_junction
          GridKit::gas_pipe
          GridKit::gas_pipe_dependency_tracking
          GridKit::gas_reservoir
          GridKit::gas_reservoir_dependency_tracking
          GridKit::testing)
add_test(NAME GasModelTest COMMAND test_gas)
install(TARGETS test_gas)
