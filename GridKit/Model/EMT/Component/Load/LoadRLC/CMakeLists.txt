gridkit_add_library(
  emt_loadrlc
  SOURCES LoadRLC.cpp
  HEADERS LoadRLC.hpp LoadRLCData.hpp
  LINK_LIBRARIES PUBLIC GridKit::emt_core)

target_link_libraries(
  emt_components
  INTERFACE GridKit::emt_loadrlc)
