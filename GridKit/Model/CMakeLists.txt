#

# [[
#  Author(s):
#    - Cameron Rutherford <cameron.rutherford@pnnl.gov>
#]]

add_subdirectory(PhasorDynamics)
add_subdirectory(PowerFlow)
add_subdirectory(PowerElectronics)
add_subdirectory(OptimalPowerFlow)

if(GRIDKIT_ENABLE_ENZYME)
  gridkit_add_library(
    steady_state
    SOURCES SteadyStateEnzyme.cpp
    HEADERS SteadyState.hpp
    LINK_LIBRARIES
      PRIVATE
      ClangEnzymeFlags
      PUBLIC
      GridKit::optimal_power_flow_core
      PUBLIC
      GridKit::phasor_dynamics_gen_classical
      PUBLIC
      GridKit::phasor_dynamics_governor_tgov1
    COMPILE_OPTIONS
      PRIVATE
      -mllvm
      -enzyme-auto-sparsity=1
      -fno-math-errno)
endif()

install(
  FILES ConfigurationChecks.hpp
        DataReader.hpp
        Evaluator.hpp
        OptimizationEvaluator.hpp
        VariableMonitor.hpp
        VariableMonitorController.hpp
  DESTINATION include/GridKit/Model)
