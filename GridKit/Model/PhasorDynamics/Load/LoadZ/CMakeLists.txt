# [[
#  Author(s):
#    - Cameron Rutherford <cameron.rutherford@pnnl.gov>
# ]]

set(_install_headers LoadZ.hpp LoadZData.hpp)

if(GRIDKIT_ENABLE_ENZYME)
  gridkit_add_library(
    phasor_dynamics_loadz
    SOURCES LoadZEnzyme.cpp
    HEADERS ${_install_headers}
    LINK_LIBRARIES
      PRIVATE
      $<BUILD_INTERFACE:GridKit::enzyme>
      PUBLIC
      GridKit::phasor_dynamics_core)
else()
  gridkit_add_library(
    phasor_dynamics_loadz
    SOURCES LoadZ.cpp
    LINK_LIBRARIES PUBLIC GridKit::phasor_dynamics_core
    HEADERS ${_install_headers})
endif()

gridkit_add_library(
  phasor_dynamics_loadz_dependency_tracking
  SOURCES LoadZDependencyTracking.cpp
  LINK_LIBRARIES PUBLIC GridKit::phasor_dynamics_core)

# Link to interface target for all components
target_link_libraries(
  phasor_dynamics_components
  INTERFACE GridKit::phasor_dynamics_loadz)
target_link_libraries(
  phasor_dynamics_components_dependency_tracking
  INTERFACE GridKit::phasor_dynamics_loadz_dependency_tracking)
