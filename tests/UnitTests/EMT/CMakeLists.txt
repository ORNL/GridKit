add_executable(test_emt_loadz runLoadZTests.cpp)
target_link_libraries(
  test_emt_loadz GridKit::emt_systemmodel GridKit::testing)
target_include_directories(
  test_emt_loadz
  PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

add_executable(test_emt_vectorfit runVectorFitTests.cpp)
target_link_libraries(
  test_emt_vectorfit GridKit::emt_systemmodel GridKit::testing)
target_include_directories(
  test_emt_vectorfit
  PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

add_executable(test_emt_system runSystemTests.cpp)
target_link_libraries(
  test_emt_system GridKit::emt_systemmodel GridKit::testing)
target_include_directories(
  test_emt_system
  PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

add_test(NAME EMTLoadZTest COMMAND test_emt_loadz)
add_test(NAME EMTVectorFitTest COMMAND test_emt_vectorfit)
add_test(NAME EMTSystemTest COMMAND test_emt_system)

install(TARGETS test_emt_loadz test_emt_vectorfit test_emt_system RUNTIME DESTINATION bin)
