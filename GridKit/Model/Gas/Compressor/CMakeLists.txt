set(_install_headers Compressor.hpp CompressorData.hpp)

if(GRIDKIT_ENABLE_ENZYME)
  gridkit_add_library(
    gas_compressor
    SOURCES CompressorEnzyme.cpp
    HEADERS ${_install_headers}
    LINK_LIBRARIES
      PRIVATE
      ClangEnzymeFlags
      PUBLIC
      GridKit::phasor_dynamics_core
      GridKit::phasor_dynamics_signal
    COMPILE_OPTIONS
      PRIVATE
      -mllvm
      -enzyme-auto-sparsity=1
      -fno-math-errno)
else()
  gridkit_add_library(
    gas_compressor
    SOURCES Compressor.cpp
    LINK_LIBRARIES PUBLIC GridKit::phasor_dynamics_core GridKit::phasor_dynamics_signal
    HEADERS ${_install_headers})
endif()

gridkit_add_library(
  gas_compressor_dependency_tracking
  SOURCES CompressorDependencyTracking.cpp
  LINK_LIBRARIES PUBLIC GridKit::phasor_dynamics_core
                 GridKit::phasor_dynamics_signal_dependency_tracking)
