add_executable(Initialization Initialization.cpp)
target_link_libraries(
  Initialization
  PUBLIC GridKit::optimal_power_flow_systemmodel
         GridKit::phasor_dynamics_systemmodel
         GridKit::solvers_opt_steady
         GridKit::utilities_cli_args)
target_include_directories(
  Initialization
  PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)
# Fortran linker needed to link to HSL solvers
set_property(TARGET Initialization PROPERTY LINKER_LANGUAGE Fortran)
install(TARGETS Initialization RUNTIME DESTINATION bin)

gridkit_example_add_file(${CMAKE_SOURCE_DIR}/cases/PhasorDynamics/TwoArea/TwoArea.case.json)
gridkit_example_add_file(TwoArea.init.state.json)
add_test(
  NAME Initialization_TwoArea
  COMMAND
    Initialization --case-file TwoArea.case.json --state-file TwoArea.init.state.json
    --output-state-file TwoArea.state.json
  WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(Initialization_TwoArea PROPERTIES FIXTURES_SETUP TwoArea)

gridkit_example_add_file(TwoArea-loads.init.state.json)
add_test(
  NAME Initialization_TwoArea_loads
  COMMAND
    Initialization --case-file TwoArea.case.json --state-file TwoArea-loads.init.state.json
    --output-state-file TwoArea-loads.state.json
  WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})

if(TARGET SUNDIALS::idas)
  gridkit_example_add_file(TwoArea.solver.json)
  add_test(
    NAME DynamicSimulation_TwoArea
    COMMAND DynamicSimulation TwoArea.solver.json
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
  set_tests_properties(DynamicSimulation_TwoArea PROPERTIES FIXTURES_REQUIRED TwoArea)
endif()
