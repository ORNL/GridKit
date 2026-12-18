set(_install_headers Pipe.hpp PipeData.hpp)

if(GRIDKIT_ENABLE_ENZYME)
  gridkit_add_library(
    gas_pipe
    SOURCES PipeEnzyme.cpp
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
    gas_pipe
    SOURCES Pipe.cpp
    LINK_LIBRARIES PUBLIC GridKit::phasor_dynamics_core
    HEADERS ${_install_headers})
endif()

gridkit_add_library(
  gas_pipe_dependency_tracking
  SOURCES PipeDependencyTracking.cpp
  LINK_LIBRARIES PUBLIC GridKit::phasor_dynamics_core)
