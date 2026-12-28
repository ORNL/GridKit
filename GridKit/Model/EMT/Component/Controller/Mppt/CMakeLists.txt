gridkit_add_library(
  emt_mppt
  SOURCES MpptEnzyme.cpp
  HEADERS Mppt.hpp MpptData.hpp
  LINK_LIBRARIES
    PRIVATE
    $<BUILD_INTERFACE:GridKit::enzyme>
    PUBLIC
    GridKit::emt_core)

target_link_libraries(
  emt_components
  INTERFACE GridKit::emt_mppt)
