if(GRIDKIT_ENABLE_ENZYME)
  set(_junction_source JunctionEnzyme.cpp)
else()
  set(_junction_source Junction.cpp)
endif()

gridkit_add_library(
  gas_junction
  SOURCES ${_junction_source}
  HEADERS Junction.hpp JunctionData.hpp
  LINK_LIBRARIES PUBLIC GridKit::phasor_dynamics_core GridKit::phasor_dynamics_signal)

gridkit_add_library(
  gas_junction_dependency_tracking
  SOURCES JunctionDependencyTracking.cpp
  LINK_LIBRARIES PUBLIC GridKit::phasor_dynamics_core
                 GridKit::phasor_dynamics_signal_dependency_tracking)
