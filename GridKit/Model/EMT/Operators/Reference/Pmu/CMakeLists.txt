gridkit_add_library(
  emt_pmu
  SOURCES PmuEnzyme.cpp
  HEADERS Pmu.hpp PmuData.hpp
  LINK_LIBRARIES
    PRIVATE
    $<BUILD_INTERFACE:GridKit::enzyme>
    PUBLIC
    GridKit::emt_core)

target_link_libraries(
  emt_components
  INTERFACE GridKit::emt_pmu)
