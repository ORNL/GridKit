gridkit_add_library(
  emt_bridge
  SOURCES BridgeEnzyme.cpp
  HEADERS Bridge.hpp BridgeData.hpp
  LINK_LIBRARIES
    PRIVATE
    $<BUILD_INTERFACE:GridKit::enzyme>
    PUBLIC
    GridKit::emt_core)

target_link_libraries(
  emt_components
  INTERFACE GridKit::emt_bridge)
