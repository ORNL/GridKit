#

# [[
#  Author(s):
#    - Cameron Rutherford <cameron.rutherford@pnnl.gov>
#]]

add_subdirectory(Signals)
add_subdirectory(Controller)
add_subdirectory(EMT)
add_subdirectory(PhasorDynamics)
add_subdirectory(PowerFlow)
add_subdirectory(PowerElectronics)
add_subdirectory(OptimalPowerFlow)

install(
  FILES ComponentManifest.hpp
        ConfigurationChecks.hpp
        ContributionMap.hpp
        EvaluationView.hpp
        SparseAssembly.hpp
        DataReader.hpp
        Evaluator.hpp
        EvaluatorTraits.hpp
        OptimizationEvaluator.hpp
        VariableMonitor.hpp
        VariableMonitorController.hpp
        VariableMonitorImpl.hpp
  DESTINATION include/GridKit/Model)
