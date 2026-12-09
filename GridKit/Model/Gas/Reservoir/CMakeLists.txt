set(_install_headers Reservoir.hpp ReservoirData.hpp)

if(GRIDKIT_ENABLE_ENZYME)
  gridkit_add_library(
    gas_reservoir
    SOURCES ReservoirEnzyme.cpp
    HEADERS ${_install_headers}
    LINK_LIBRARIES
      PRIVATE
      ClangEnzymeFlags
      PUBLIC
      GridKit::phasor_dynamics_core
    COMPILE_OPTIONS
      PRIVATE
      -mllvm
      -enzyme-auto-sparsity=1
      -fno-math-errno)
else()
  gridkit_add_library(
    gas_reservoir
    SOURCES Reservoir.cpp
    LINK_LIBRARIES PUBLIC GridKit::phasor_dynamics_core
    HEADERS ${_install_headers})
endif()

gridkit_add_library(
  gas_reservoir_dependency_tracking
  SOURCES ReservoirDependencyTracking.cpp
  LINK_LIBRARIES PUBLIC GridKit::phasor_dynamics_core)

# Link to interface target for all components
target_link_libraries(
  phasor_dynamics_components
  INTERFACE GridKit::gas_reservoir)
target_link_libraries(
  phasor_dynamics_components_dependency_tracking
  INTERFACE GridKit::gas_reservoir_dependency_tracking)
