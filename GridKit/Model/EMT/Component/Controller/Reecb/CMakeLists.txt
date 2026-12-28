gridkit_add_library(
  emt_reecb
  SOURCES ReecbEnzyme.cpp
  HEADERS Reecb.hpp ReecbData.hpp
  LINK_LIBRARIES
    PRIVATE
    $<BUILD_INTERFACE:GridKit::enzyme>
    PUBLIC
    GridKit::emt_core)

target_link_libraries(
  emt_components
  INTERFACE GridKit::emt_reecb)
