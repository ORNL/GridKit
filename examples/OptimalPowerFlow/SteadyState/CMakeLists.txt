add_executable(SteadyState SteadyState.cpp)
target_link_libraries(
  SteadyState
  PUBLIC GridKit::optimal_power_flow_systemmodel
         GridKit::phasor_dynamics_systemmodel
         GridKit::solvers_opt_steady
         GridKit::utilities_cli_args)
target_include_directories(
  SteadyState
  PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)
# Fortran linker needed to link to HSL solvers
set_property(TARGET SteadyState PROPERTY LINKER_LANGUAGE Fortran)
install(TARGETS SteadyState RUNTIME DESTINATION bin)

# Case folder and name, voltage limits, and the optimal loading from the first solve
function(
  gridkit_steady_state_test
  folder
  case
  vmin
  vmax
  loading)
  gridkit_example_add_file(${CMAKE_SOURCE_DIR}/cases/PhasorDynamics/${folder}/${case}.case.json)
  gridkit_example_add_file(${CMAKE_SOURCE_DIR}/cases/PhasorDynamics/${folder}/${case}.state.json)
  add_test(
    NAME SteadyState_${case}
    COMMAND
      SteadyState --case-file ${case}.case.json --state-file ${case}.state.json --voltage-min
      ${vmin} --voltage-max ${vmax} --reference-loading ${loading}
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
endfunction()

gridkit_steady_state_test(
  Toy
  ThreeBusGenrou
  0.95
  1.05
  0.458911814)
gridkit_steady_state_test(
  ACTIVSg500
  ACTIVSg500
  0.9
  1.1
  19.7071029)
gridkit_steady_state_test(
  ACTIVSg2000
  ACTIVSg2000
  0.9
  1.1
  360.318488)
