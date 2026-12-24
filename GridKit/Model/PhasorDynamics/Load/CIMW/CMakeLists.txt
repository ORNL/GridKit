# [[
#  Author(s):
#    - Luke Lowery <lukel@tamu.edu>
# ]]

set(_install_headers Cimw.hpp CimwData.hpp)

if(GRIDKIT_ENABLE_ENZYME)
  gridkit_add_library(
    phasor_dynamics_cimw
    SOURCES CimwEnzyme.cpp
    HEADERS ${_install_headers}
    LINK_LIBRARIES
      PUBLIC
      GridKit::phasor_dynamics_core
      PRIVATE
      ClangEnzymeFlags
    COMPILE_OPTIONS
      PRIVATE
      -mllvm
      -enzyme-auto-sparsity=1
      -fno-math-errno)
else()
  gridkit_add_library(
    phasor_dynamics_cimw
    SOURCES Cimw.cpp
    HEADERS ${_install_headers}
    LINK_LIBRARIES PUBLIC GridKit::phasor_dynamics_core)
endif()

gridkit_add_library(
  phasor_dynamics_cimw_dependency_tracking
  SOURCES CimwDependencyTracking.cpp
  LINK_LIBRARIES PUBLIC GridKit::phasor_dynamics_core)

target_link_libraries(
  phasor_dynamics_components
  INTERFACE GridKit::phasor_dynamics_cimw)
target_link_libraries(
  phasor_dynamics_components_dependency_tracking
  INTERFACE GridKit::phasor_dynamics_cimw_dependency_tracking)
