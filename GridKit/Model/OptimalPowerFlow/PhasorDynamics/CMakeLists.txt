gridkit_add_library(
  optimal_power_flow_phasor_dynamics
  SOURCES SteadyState.cpp
  HEADERS SteadyState.hpp
  LINK_LIBRARIES
    PUBLIC
    GridKit::optimal_power_flow_core
    PUBLIC
    GridKit::phasor_dynamics_systemmodel)
