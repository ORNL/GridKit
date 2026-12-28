# [[
#  Author(s):
#    - Cameron Rutherford <cameron.rutherford@pnnl.gov>
#    - Slaven Peles <peless@ornl.gov>
# ]]

gridkit_add_library(
  signals
  SOURCES SignalNode.cpp
  HEADERS SignalNode.hpp SignalNodeData.hpp SignalNodeSet.hpp
  LINK_LIBRARIES GridKit::signals_core)

gridkit_add_library(
  signals_dependency_tracking
  SOURCES SignalNodeDependencyTracking.cpp
  LINK_LIBRARIES GridKit::signals_core)
