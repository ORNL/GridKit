gridkit_add_library(
  emt_dc_link_control
  SOURCES DcLinkControlEnzyme.cpp
  HEADERS DcLinkControl.hpp DcLinkControlData.hpp
  LINK_LIBRARIES
    PRIVATE
    $<BUILD_INTERFACE:GridKit::enzyme>
    PUBLIC
    GridKit::emt_core)

target_link_libraries(
  emt_components
  INTERFACE GridKit::emt_dc_link_control)
