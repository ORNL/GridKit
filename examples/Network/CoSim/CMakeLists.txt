gridkit_example_add_file(TwoBusCoSimClient.case.json)
gridkit_example_add_file(TwoBusCoSimClient.state.json)
gridkit_example_add_file(TwoBusCoSimClient.solo.case.json)
gridkit_example_add_file(TwoBusCoSimClient.solo.state.json)
gridkit_example_add_file(TwoBusCoSimClient.solver.json)
gridkit_example_add_file(TwoBusCoSimServer.case.json)
gridkit_example_add_file(TwoBusCoSimServer.state.json)
gridkit_example_add_file(TwoBusCoSimServer.solo.case.json)
gridkit_example_add_file(TwoBusCoSimServer.solo.state.json)
gridkit_example_add_file(TwoBusCoSimServer.solver.json)
gridkit_example_add_file(ThreeBusCoSimClient.case.json)
gridkit_example_add_file(ThreeBusCoSimClient.state.json)
gridkit_example_add_file(ThreeBusCoSimServer.case.json)
gridkit_example_add_file(ThreeBusCoSimServer.state.json)
gridkit_example_add_file(IEEE39Generator.case.json)
gridkit_example_add_file(IEEE39Grid.case.json)
gridkit_example_add_file(run_cosim.sh)

add_executable(CoSimClient CoSimClient.cpp)
target_link_libraries(
  CoSimClient
  PUBLIC GridKit::utilities_cli_args
         GridKit::phasor_dynamics_systemmodel
         GridKit::solvers_dyn
         cppzmq)

add_executable(CoSimServer CoSimServer.cpp)
target_link_libraries(
  CoSimServer
  PUBLIC GridKit::utilities_cli_args
         GridKit::phasor_dynamics_systemmodel
         GridKit::solvers_dyn
         cppzmq)

add_test(
  NAME CoSimExample
  COMMAND bash run_cosim.sh
  WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})

set_tests_properties(CoSimExample PROPERTIES TIMEOUT 30)

add_test(
  NAME IEEE39CoSimExample
  COMMAND bash run_cosim.sh IEEE39Generator.case.json IEEE39Grid.case.json
  WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(
  IEEE39CoSimExample
  PROPERTIES TIMEOUT
             30
             RESOURCE_LOCK
             cosim_port_8800)
set_tests_properties(CoSimExample PROPERTIES RESOURCE_LOCK cosim_port_8800)
