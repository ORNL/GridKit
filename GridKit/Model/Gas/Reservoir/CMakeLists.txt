set(_install_headers Reservoir.hpp ReservoirData.hpp)

gridkit_add_library(
  gas_reservoir
  SOURCES Reservoir.cpp
  HEADERS ${_install_headers}
  LINK_LIBRARIES GridKit::phasor_dynamics_core GridKit::signals)

gridkit_add_library(
  gas_reservoir_dependency_tracking
  SOURCES ReservoirDependencyTracking.cpp
  LINK_LIBRARIES GridKit::phasor_dynamics_core GridKit::signals_dependency_tracking)
