gridkit_add_library(
  optimal_power_flow_phasor_steady_state_components
  SOURCES Controller/REECB/ReecbEnzyme.cpp
          Controller/REPCA/RepcaEnzyme.cpp
          Converter/REGCA/RegcaEnzyme.cpp
          Exciter/ESDC1A/Esdc1aEnzyme.cpp
          Exciter/IEEET1/Ieeet1Enzyme.cpp
          Exciter/SCRX/ScrxEnzyme.cpp
          Exciter/SEXS-PTI/SexsPtiEnzyme.cpp
          Governor/GASTPTI/GastPtiEnzyme.cpp
          Governor/HYGOV/HygovEnzyme.cpp
          Governor/Tgov1/Tgov1Enzyme.cpp
          Machine/GENROU/GenrouEnzyme.cpp
          Machine/GENSAL/GensalEnzyme.cpp
          Machine/GenClassical/GenClassicalEnzyme.cpp
          Stabilizer/IEEEST/IeeestEnzyme.cpp
  LINK_LIBRARIES
    PRIVATE
    ClangEnzymeFlags
    PUBLIC
    GridKit::optimal_power_flow_core
  COMPILE_OPTIONS
    PRIVATE
    -mllvm
    -enzyme-auto-sparsity=1
    -fno-math-errno)

gridkit_add_library(
  optimal_power_flow_phasor_steady_state_components_dependency_tracking
  SOURCES Controller/REECB/ReecbDependencyTracking.cpp
          Controller/REPCA/RepcaDependencyTracking.cpp
          Converter/REGCA/RegcaDependencyTracking.cpp
          Exciter/ESDC1A/Esdc1aDependencyTracking.cpp
          Exciter/IEEET1/Ieeet1DependencyTracking.cpp
          Exciter/SCRX/ScrxDependencyTracking.cpp
          Exciter/SEXS-PTI/SexsPtiDependencyTracking.cpp
          Governor/GASTPTI/GastPtiDependencyTracking.cpp
          Governor/HYGOV/HygovDependencyTracking.cpp
          Governor/Tgov1/Tgov1DependencyTracking.cpp
          Machine/GENROU/GenrouDependencyTracking.cpp
          Machine/GENSAL/GensalDependencyTracking.cpp
          Machine/GenClassical/GenClassicalDependencyTracking.cpp
          Stabilizer/IEEEST/IeeestDependencyTracking.cpp
  LINK_LIBRARIES PUBLIC GridKit::optimal_power_flow_core)

install(
  DIRECTORY Controller
            Converter
            Exciter
            Governor
            Machine
            Stabilizer
  DESTINATION include/GridKit/Model/OptimalPowerFlow/PhasorSteadyState
  FILES_MATCHING
  PATTERN "*.hpp"
  PATTERN "*Impl.hpp" EXCLUDE)

# Link to interface target for all components
target_link_libraries(
  optimal_power_flow_components
  INTERFACE GridKit::optimal_power_flow_phasor_steady_state_components)
target_link_libraries(
  optimal_power_flow_components_dependency_tracking
  INTERFACE GridKit::optimal_power_flow_phasor_steady_state_components_dependency_tracking)
