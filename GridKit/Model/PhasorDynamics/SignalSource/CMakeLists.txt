set(_install_headers
    ConstantSignalSource.hpp
    ConstantSignalSourceData.hpp
    FunctionSignalSource.hpp
    FunctionSignalSourceData.hpp)

if(GRIDKIT_ENABLE_ENZYME)
  gridkit_add_library(
    phasor_dynamics_signalsource
    SOURCES ConstantSignalSourceEnzyme.cpp FunctionSignalSource.cpp
    HEADERS ${_install_headers}
    LINK_LIBRARIES
      PUBLIC
      GridKit::phasor_dynamics_core
      PUBLIC
      GridKit::phasor_dynamics_signal
      PRIVATE
      ClangEnzymeFlags
    COMPILE_OPTIONS
      PRIVATE
      -mllvm
      -enzyme-auto-sparsity=1
      -fno-math-errno)
else()
  gridkit_add_library(
    phasor_dynamics_signalsource
    SOURCES ConstantSignalSource.cpp FunctionSignalSource.cpp
    HEADERS ${_install_headers}
    LINK_LIBRARIES GridKit::phasor_dynamics_core GridKit::phasor_dynamics_signal)
endif()

gridkit_add_library(
  phasor_dynamics_signalsource_dependency_tracking
  SOURCES ConstantSignalSourceDependencyTracking.cpp FunctionSignalSourceDependencyTracking.cpp
  LINK_LIBRARIES GridKit::phasor_dynamics_core GridKit::phasor_dynamics_signal_dependency_tracking)

# Link to interface target for all components
target_link_libraries(
  phasor_dynamics_components
  INTERFACE GridKit::phasor_dynamics_signalsource)
target_link_libraries(
  phasor_dynamics_components_dependency_tracking
  INTERFACE GridKit::phasor_dynamics_signalsource_dependency_tracking)
