add_executable(Initialization Initialization.cpp)
target_include_directories(
  Initialization
  PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)
target_link_libraries(
  Initialization
  PUBLIC GridKit::optimal_power_flow_systemmodel GridKit::solvers_opt_steady
         GridKit::utilities_cli_args)
# Fortran linker needed to link to HSL solvers
set_property(TARGET Initialization PROPERTY LINKER_LANGUAGE Fortran)
install(TARGETS Initialization RUNTIME DESTINATION bin)

gridkit_example_add_file(TwoBusZipLoad.case.json)
gridkit_example_add_file(TwoBusZipLoad-demand.state.json)
add_test(
  NAME Initialization_TwoBusZipLoad
  COMMAND
    Initialization --case-file TwoBusZipLoad.case.json --state-file TwoBusZipLoad-demand.state.json
    --output-state-file TwoBusZipLoad.state.json
  WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(Initialization_TwoBusZipLoad PROPERTIES FIXTURES_SETUP TwoBusZipLoad)

if(TARGET SUNDIALS::idas)
  gridkit_example_add_file(TwoBusZipLoad.solver.json)
  add_test(
    NAME DynamicSimulation_TwoBusZipLoad
    COMMAND DynamicSimulation TwoBusZipLoad.solver.json
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
  set_tests_properties(DynamicSimulation_TwoBusZipLoad PROPERTIES FIXTURES_REQUIRED TwoBusZipLoad)
endif()
