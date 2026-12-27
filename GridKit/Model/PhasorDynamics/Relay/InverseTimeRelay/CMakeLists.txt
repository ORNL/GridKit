if(GRIDKIT_ENABLE_ENZYME)
  gridkit_add_library(
    phasor_dynamics_relay_inverse_time_relay
    SOURCES InverseTimeRelayEnzyme.cpp
    HEADERS InverseTimeRelay.hpp InverseTimeRelayData.hpp
    LINK_LIBRARIES
      PUBLIC GridKit::phasor_dynamics_core GridKit::phasor_dynamics_signal
      PRIVATE ClangEnzymeFlags
    COMPILE_OPTIONS PRIVATE -mllvm -enzyme-auto-sparsity=1 -fno-math-errno)
else()
  gridkit_add_library(
    phasor_dynamics_relay_inverse_time_relay
    SOURCES InverseTimeRelay.cpp
    HEADERS InverseTimeRelay.hpp InverseTimeRelayData.hpp
    LINK_LIBRARIES PUBLIC GridKit::phasor_dynamics_core GridKit::phasor_dynamics_signal)
endif()

gridkit_add_library(
  phasor_dynamics_relay_inverse_time_relay_dependency_tracking
  SOURCES InverseTimeRelayDependencyTracking.cpp
  LINK_LIBRARIES PUBLIC GridKit::phasor_dynamics_core GridKit::phasor_dynamics_signal_dependency_tracking)

target_link_libraries(phasor_dynamics_components INTERFACE GridKit::phasor_dynamics_relay_inverse_time_relay)
target_link_libraries(
  phasor_dynamics_components_dependency_tracking
  INTERFACE GridKit::phasor_dynamics_relay_inverse_time_relay_dependency_tracking)
