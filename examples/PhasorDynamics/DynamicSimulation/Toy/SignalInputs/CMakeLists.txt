gridkit_example_add_file(${CMAKE_SOURCE_DIR}/examples/Network/CoSim/ThreeBusCoSimServer.case.json)
gridkit_example_add_file(${CMAKE_SOURCE_DIR}/examples/Network/CoSim/ThreeBusCoSimServer.state.json)
gridkit_example_add_file(Voltage.solver.json)
gridkit_example_add_file(voltage.csv)

add_test(NAME PhasorDynamicsSignalInputs COMMAND DynamicSimulation Voltage.solver.json)
