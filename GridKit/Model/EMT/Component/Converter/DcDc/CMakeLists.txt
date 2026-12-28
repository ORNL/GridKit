gridkit_add_library(
  emt_dcdc
  SOURCES DcDcEnzyme.cpp
  HEADERS DcDc.hpp DcDcData.hpp
  LINK_LIBRARIES
    PRIVATE
    $<BUILD_INTERFACE:GridKit::enzyme>
    PUBLIC
    GridKit::emt_core)

target_link_libraries(
  emt_components
  INTERFACE GridKit::emt_dcdc)
