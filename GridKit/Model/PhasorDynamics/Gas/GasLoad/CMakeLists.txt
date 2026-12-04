# [[
#  Author(s):
#    - Luke Lowery <lukel@tamu.edu>
# ]]

set(_install_headers GasLoad.hpp GasLoadData.hpp)

if(GRIDKIT_ENABLE_ENZYME)
  set(_gas_load_sources GasLoadEnzyme.cpp)
else()
  set(_gas_load_sources GasLoad.cpp)
endif()

gridkit_add_library(
  phasor_dynamics_gas_load
  SOURCES ${_gas_load_sources}
  HEADERS ${_install_headers}
  LINK_LIBRARIES PUBLIC GridKit::phasor_dynamics_core)

gridkit_add_library(
  phasor_dynamics_gas_load_dependency_tracking
  SOURCES GasLoadDependencyTracking.cpp
  LINK_LIBRARIES PUBLIC GridKit::phasor_dynamics_core)

# Link to interface target for all components
target_link_libraries(
  phasor_dynamics_components
  INTERFACE GridKit::phasor_dynamics_gas_load)
target_link_libraries(
  phasor_dynamics_components_dependency_tracking
  INTERFACE GridKit::phasor_dynamics_gas_load_dependency_tracking)
