gridkit_add_library(
  emt_ieeest
  SOURCES IeeestEnzyme.cpp
  HEADERS Ieeest.hpp IeeestData.hpp
  LINK_LIBRARIES
    PRIVATE
    $<BUILD_INTERFACE:GridKit::enzyme>
    PUBLIC
    GridKit::emt_core)

target_link_libraries(
  emt_components
  INTERFACE GridKit::emt_ieeest)
