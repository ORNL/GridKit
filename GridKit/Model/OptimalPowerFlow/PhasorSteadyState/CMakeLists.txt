gridkit_add_library(
  optimal_power_flow_phasor_steady_state_components
  SOURCES Machine/GENROU/GenrouEnzyme.cpp
  LINK_LIBRARIES
    PRIVATE
    ClangEnzymeFlags
    PUBLIC
    GridKit::optimal_power_flow_core
  COMPILE_OPTIONS
    PRIVATE
    -mllvm
    -enzyme-auto-sparsity=1
    -fno-math-errno)

gridkit_add_library(
  optimal_power_flow_phasor_steady_state_components_dependency_tracking
  SOURCES Machine/GENROU/GenrouDependencyTracking.cpp
  LINK_LIBRARIES PUBLIC GridKit::optimal_power_flow_core)

install(
  DIRECTORY Machine
  DESTINATION include/GridKit/Model/OptimalPowerFlow/PhasorSteadyState
  FILES_MATCHING
  PATTERN "*.hpp"
  PATTERN "*Impl.hpp" EXCLUDE)

# Link to interface target for all components
target_link_libraries(
  optimal_power_flow_components
  INTERFACE GridKit::optimal_power_flow_phasor_steady_state_components)
target_link_libraries(
  optimal_power_flow_components_dependency_tracking
  INTERFACE GridKit::optimal_power_flow_phasor_steady_state_components_dependency_tracking)
