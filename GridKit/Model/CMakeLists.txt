#

# [[
#  Author(s):
#    - Cameron Rutherford <cameron.rutherford@pnnl.gov>
#]]

add_subdirectory(Signals)
add_subdirectory(EMT)
add_subdirectory(PhasorDynamics)
add_subdirectory(PowerFlow)
add_subdirectory(PowerElectronics)
add_subdirectory(OptimalPowerFlow)

install(
  FILES ComponentIdentity.hpp
        ComponentManifest.hpp
        ConfigurationChecks.hpp
        DataReader.hpp
        Evaluator.hpp
        OptimizationEvaluator.hpp
        VariableMonitor.hpp
        VariableMonitorController.hpp
        VariableMonitorImpl.hpp
  DESTINATION include/GridKit/Model)
