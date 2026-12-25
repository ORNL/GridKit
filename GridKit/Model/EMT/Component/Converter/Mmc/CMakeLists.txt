gridkit_add_library(
  emt_mmc
  SOURCES MmcDependencyTracking.cpp
  HEADERS Mmc.hpp MmcData.hpp
  LINK_LIBRARIES PUBLIC GridKit::emt_bus)

target_link_libraries(
  emt_components
  INTERFACE GridKit::emt_mmc)
