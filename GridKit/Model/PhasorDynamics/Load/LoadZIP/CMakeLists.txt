set(_install_headers LoadZIP.hpp LoadZIPData.hpp)

if(GRIDKIT_ENABLE_ENZYME)
  gridkit_add_library(
    phasor_dynamics_loadzip
    SOURCES LoadZIPEnzyme.cpp
    HEADERS ${_install_headers}
    LINK_LIBRARIES
      PRIVATE
      $<BUILD_INTERFACE:GridKit::enzyme>
      PUBLIC
      GridKit::phasor_dynamics_core)
else()
  gridkit_add_library(
    phasor_dynamics_loadzip
    SOURCES LoadZIP.cpp
    LINK_LIBRARIES PUBLIC GridKit::phasor_dynamics_core
    HEADERS ${_install_headers})
endif()

gridkit_add_library(
  phasor_dynamics_loadzip_dependency_tracking
  SOURCES LoadZIPDependencyTracking.cpp
  LINK_LIBRARIES PUBLIC GridKit::phasor_dynamics_core)

# Link to interface target for all components
target_link_libraries(
  phasor_dynamics_components
  INTERFACE GridKit::phasor_dynamics_loadzip)
target_link_libraries(
  phasor_dynamics_components_dependency_tracking
  INTERFACE GridKit::phasor_dynamics_loadzip_dependency_tracking)
