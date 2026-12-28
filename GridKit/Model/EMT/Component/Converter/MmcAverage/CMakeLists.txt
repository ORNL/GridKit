gridkit_add_library(
  emt_mmc_average
  SOURCES MmcAverageEnzyme.cpp
  HEADERS MmcAverage.hpp MmcAverageData.hpp
  LINK_LIBRARIES
    PRIVATE
    $<BUILD_INTERFACE:GridKit::enzyme>
    PUBLIC
    GridKit::emt_core)

target_link_libraries(
  emt_components
  INTERFACE GridKit::emt_mmc_average)
