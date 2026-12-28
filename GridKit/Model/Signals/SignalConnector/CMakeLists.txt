# [[
#  Author(s):
#    - Cameron Rutherford <cameron.rutherford@pnnl.gov>
#    - Slaven Peles <peless@ornl.gov>
# ]]

gridkit_add_library(
  signals
  SOURCES SignalConnector.cpp
  HEADERS SignalConnector.hpp SignalConnectorData.hpp SignalConnectorSet.hpp
  LINK_LIBRARIES GridKit::signals_core)

gridkit_add_library(
  signals_dependency_tracking
  SOURCES SignalConnectorDependencyTracking.cpp
  LINK_LIBRARIES GridKit::signals_core)
