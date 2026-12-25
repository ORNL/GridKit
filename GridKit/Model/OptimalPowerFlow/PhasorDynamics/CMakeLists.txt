gridkit_add_library(
  optimal_power_flow_phasor_dynamics_components
  SOURCES Signal/SignalEnzyme.cpp SynchronousMachine/GENROU/GenrouEnzyme.cpp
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
  optimal_power_flow_phasor_dynamics_components_dependency_tracking
  SOURCES Signal/SignalDependencyTracking.cpp SynchronousMachine/GENROU/GenrouDependencyTracking.cpp
  LINK_LIBRARIES PUBLIC GridKit::optimal_power_flow_core)

install(
  DIRECTORY Signal SynchronousMachine
  DESTINATION include/GridKit/Model/OptimalPowerFlow/PhasorDynamics
  FILES_MATCHING
  PATTERN "*.hpp"
  PATTERN "*Impl.hpp" EXCLUDE)

# Link to interface target for all components
target_link_libraries(
  optimal_power_flow_components
  INTERFACE GridKit::optimal_power_flow_phasor_dynamics_components)
target_link_libraries(
  optimal_power_flow_components_dependency_tracking
  INTERFACE GridKit::optimal_power_flow_phasor_dynamics_components_dependency_tracking)
