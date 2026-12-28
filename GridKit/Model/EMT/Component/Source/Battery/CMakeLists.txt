gridkit_add_library(
  emt_battery
  SOURCES BatteryEnzyme.cpp
  HEADERS Battery.hpp BatteryData.hpp
  LINK_LIBRARIES
    PRIVATE
    $<BUILD_INTERFACE:GridKit::enzyme>
    PUBLIC
    GridKit::emt_core)

target_link_libraries(
  emt_components
  INTERFACE GridKit::emt_battery)
