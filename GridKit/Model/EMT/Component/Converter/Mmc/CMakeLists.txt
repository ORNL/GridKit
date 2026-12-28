gridkit_add_library(
  emt_mmc
  SOURCES Mmc.cpp
  HEADERS Mmc.hpp MmcData.hpp
  LINK_LIBRARIES PUBLIC GridKit::emt_core)

target_link_libraries(
  emt_components
  INTERFACE GridKit::emt_mmc)
