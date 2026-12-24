add_executable(test_model_signal runSignalTests.cpp)
target_link_libraries(
  test_model_signal
  PRIVATE GridKit::signal GridKit::testing)

add_test(NAME ModelSignalTest COMMAND test_model_signal)

install(TARGETS test_model_signal)
