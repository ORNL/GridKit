gridkit_add_library(
  emt_machine
  SOURCES MachineEnzyme.cpp
  HEADERS Machine.hpp MachineData.hpp
  LINK_LIBRARIES
    PRIVATE
    $<BUILD_INTERFACE:GridKit::enzyme>
    PUBLIC
    GridKit::emt_core)

target_link_libraries(
  emt_components
  INTERFACE GridKit::emt_machine)
