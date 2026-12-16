if(GRIDKIT_ENABLE_ENZYME)
  set(_injection_source InjectionEnzyme.cpp)
else()
  set(_injection_source Injection.cpp)
endif()

gridkit_add_library(
  gas_injection
  SOURCES ${_injection_source}
  HEADERS Injection.hpp InjectionData.hpp
  LINK_LIBRARIES PUBLIC GridKit::phasor_dynamics_core GridKit::phasor_dynamics_signal)

gridkit_add_library(
  gas_injection_dependency_tracking
  SOURCES InjectionDependencyTracking.cpp
  LINK_LIBRARIES PUBLIC GridKit::phasor_dynamics_core
                 GridKit::phasor_dynamics_signal_dependency_tracking)
