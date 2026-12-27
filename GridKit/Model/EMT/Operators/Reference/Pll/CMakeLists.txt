gridkit_add_library(
  emt_pll
  SOURCES PllEnzyme.cpp
  HEADERS Pll.hpp PllData.hpp
  LINK_LIBRARIES
    PRIVATE
    $<BUILD_INTERFACE:GridKit::enzyme>
    PUBLIC
    GridKit::emt_core)

target_link_libraries(
  emt_components
  INTERFACE GridKit::emt_pll)
