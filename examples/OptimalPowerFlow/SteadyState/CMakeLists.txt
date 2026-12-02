add_executable(SteadyState SteadyState.cpp)
target_link_libraries(
  SteadyState
  PUBLIC GridKit::optimal_power_flow_systemmodel GridKit::solvers_opt_steady
         GridKit::utilities_cli_args)
target_include_directories(
  SteadyState
  PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)
# Fortran linker needed to link to HSL solvers
set_property(TARGET SteadyState PROPERTY LINKER_LANGUAGE Fortran)
install(TARGETS SteadyState RUNTIME DESTINATION bin)

# Optimal loadings from the first solve of each case
set(_reference_loading_ThreeBusGenrou 0.458911814)
set(_reference_loading_ACTIVSg500 19.7071029)
set(_reference_loading_ACTIVSg10k 863.565833)

foreach(case IN ITEMS ThreeBusGenrou ACTIVSg500 ACTIVSg10k)
  gridkit_example_add_file(${CMAKE_SOURCE_DIR}/cases/OptimalPowerFlow/${case}/${case}.case.json)
  add_test(
    NAME SteadyState_${case}
    COMMAND
      SteadyState --case-file ${case}.case.json --reference-loading ${_reference_loading_${case}}
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
endforeach()
