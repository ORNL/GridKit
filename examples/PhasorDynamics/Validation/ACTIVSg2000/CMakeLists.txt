gridkit_example_add_file(${CMAKE_SOURCE_DIR}/cases/PhasorDynamics/ACTIVSg2000/ACTIVSg2000.case.json)
gridkit_example_add_file(
  ${CMAKE_SOURCE_DIR}/cases/PhasorDynamics/ACTIVSg2000/ACTIVSg2000.state.json)
gridkit_example_add_file(${CMAKE_SOURCE_DIR}/cases/PhasorDynamics/ACTIVSg2000/wind.csv)
gridkit_example_add_file(ACTIVSg2000.solver.json)
gridkit_example_add_file(GeneratorOutage.solver.json)
gridkit_example_add_file(constant_wind.csv)
gridkit_example_add_file(plot_outage.py)
gridkit_example_add_file(WindRamp.solver.json)
gridkit_example_add_file(wind_ramp.csv)
gridkit_example_add_file(plot_wind.py)
gridkit_example_add_file(TexasWind.solver.json)
gridkit_example_add_file(texas_wind.csv)
gridkit_example_add_file(prepare_texas_wind.py)
gridkit_example_add_file(plot_texas_wind.py)
add_subdirectory(reference)

add_test(
  NAME ACTIVSg2000_simulation
  COMMAND DynamicSimulation ACTIVSg2000.solver.json
  WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})

add_test(
  NAME ACTIVSg2000_generator_outage
  COMMAND DynamicSimulation GeneratorOutage.solver.json
  WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})

add_test(
  NAME ACTIVSg2000_wind_ramp
  COMMAND DynamicSimulation WindRamp.solver.json
  WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
