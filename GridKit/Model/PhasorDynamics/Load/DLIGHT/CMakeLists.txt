# [[
#  Author(s):
#    - Luke Lowery <lukel@tamu.edu>
# ]]

set(_install_headers Dlight.hpp DlightData.hpp)

if(GRIDKIT_ENABLE_ENZYME)
  gridkit_add_library(
    phasor_dynamics_dlight
    SOURCES DlightEnzyme.cpp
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
    phasor_dynamics_dlight
    SOURCES Dlight.cpp
    HEADERS ${_install_headers}
    LINK_LIBRARIES PUBLIC GridKit::phasor_dynamics_core)
endif()

gridkit_add_library(
  phasor_dynamics_dlight_dependency_tracking
  SOURCES DlightDependencyTracking.cpp
  LINK_LIBRARIES PUBLIC GridKit::phasor_dynamics_core)

target_link_libraries(
  phasor_dynamics_components
  INTERFACE GridKit::phasor_dynamics_dlight)
target_link_libraries(
  phasor_dynamics_components_dependency_tracking
  INTERFACE GridKit::phasor_dynamics_dlight_dependency_tracking)
