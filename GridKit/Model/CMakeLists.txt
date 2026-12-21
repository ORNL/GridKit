#

# [[
#  Author(s):
#    - Cameron Rutherford <cameron.rutherford@pnnl.gov>
#]]

add_subdirectory(PhasorDynamics)

install(
  FILES ConfigurationChecks.hpp
        DataReader.hpp
        Evaluator.hpp
        OptimizationEvaluator.hpp
        VariableMonitor.hpp
        VariableMonitorController.hpp
  DESTINATION include/GridKit/Model)
