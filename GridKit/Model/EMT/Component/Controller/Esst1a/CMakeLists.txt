gridkit_add_library(
  emt_esst1a
  SOURCES Esst1aEnzyme.cpp
  HEADERS Esst1a.hpp Esst1aData.hpp
  LINK_LIBRARIES
    PRIVATE
    $<BUILD_INTERFACE:GridKit::enzyme>
    PUBLIC
    GridKit::emt_core)

target_link_libraries(
  emt_components
  INTERFACE GridKit::emt_esst1a)
