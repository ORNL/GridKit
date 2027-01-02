# [[
#  Author(s):
#    - Cameron Rutherford <cameron.rutherford@pnnl.gov>
#    - Slaven Peles <peless@ornl.gov>
# ]]

set(_install_headers Branch.hpp BranchData.hpp)

if(GRIDKIT_ENABLE_ENZYME)
  gridkit_add_library(
    phasor_dynamics_branch
    SOURCES BranchEnzyme.cpp
    HEADERS ${_install_headers}
    LINK_LIBRARIES
      PRIVATE
      $<BUILD_INTERFACE:GridKit::enzyme>
      PUBLIC
      GridKit::phasor_dynamics_core)
else()
  gridkit_add_library(
    phasor_dynamics_branch
    SOURCES Branch.cpp
    HEADERS ${_install_headers}
    LINK_LIBRARIES PUBLIC GridKit::phasor_dynamics_core)
endif()

gridkit_add_library(
  phasor_dynamics_branch_dependency_tracking
  SOURCES BranchDependencyTracking.cpp
  LINK_LIBRARIES PUBLIC GridKit::phasor_dynamics_core)

target_link_libraries(
  phasor_dynamics_branch
  PUBLIC GridKit::signals)
target_link_libraries(
  phasor_dynamics_branch_dependency_tracking
  PUBLIC GridKit::signals_dependency_tracking)

# Link to interface target for all components
target_link_libraries(
  phasor_dynamics_components
  INTERFACE GridKit::phasor_dynamics_branch)
target_link_libraries(
  phasor_dynamics_components_dependency_tracking
  INTERFACE GridKit::phasor_dynamics_branch_dependency_tracking)
