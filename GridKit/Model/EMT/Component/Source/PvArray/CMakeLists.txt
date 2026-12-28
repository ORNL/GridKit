gridkit_add_library(
  emt_pv_array
  SOURCES PvArrayEnzyme.cpp
  HEADERS PvArray.hpp PvArrayData.hpp
  LINK_LIBRARIES
    PRIVATE
    $<BUILD_INTERFACE:GridKit::enzyme>
    PUBLIC
    GridKit::emt_core)

target_link_libraries(
  emt_components
  INTERFACE GridKit::emt_pv_array)
