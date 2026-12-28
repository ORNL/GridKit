# [[
#  Author(s):
#    - Slaven Peles <peless@ornl.gov>
# ]]

# Signal ports and nodes shared by all model families
gridkit_add_library(
  signals_core
  INTERFACE_TARGET
  HEADERS Port.hpp
          SignalInlet.hpp
          SignalOutlet.hpp
          SignalPorts.hpp
          SignalModelData.hpp
  LINK_LIBRARIES
    INTERFACE
    GridKit::definitions
    INTERFACE
    GridKit::Utilities
    INTERFACE
    GridKit::utilities_logger)

add_subdirectory(SignalConnector)
