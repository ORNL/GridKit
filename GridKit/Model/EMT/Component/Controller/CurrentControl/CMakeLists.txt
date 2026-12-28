gridkit_add_library(
  emt_current_control
  SOURCES CurrentControlEnzyme.cpp
  HEADERS CurrentControl.hpp CurrentControlData.hpp
  LINK_LIBRARIES
    PRIVATE
    $<BUILD_INTERFACE:GridKit::enzyme>
    PUBLIC
    GridKit::emt_core)

target_link_libraries(
  emt_components
  INTERFACE GridKit::emt_current_control)
