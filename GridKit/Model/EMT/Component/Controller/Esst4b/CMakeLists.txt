gridkit_add_library(
  emt_esst4b
  SOURCES Esst4bEnzyme.cpp
  HEADERS Esst4b.hpp Esst4bData.hpp
  LINK_LIBRARIES
    PRIVATE
    $<BUILD_INTERFACE:GridKit::enzyme>
    PUBLIC
    GridKit::emt_core)

target_link_libraries(
  emt_components
  INTERFACE GridKit::emt_esst4b)
