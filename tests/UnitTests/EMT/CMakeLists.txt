add_executable(test_emt_system runSystemTests.cpp)
target_link_libraries(
  test_emt_system GridKit::emt_systemmodel GridKit::testing)

add_test(NAME EMTSystemTest COMMAND test_emt_system)

install(TARGETS test_emt_system RUNTIME DESTINATION bin)
