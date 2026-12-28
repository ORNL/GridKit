gridkit_add_library(
  emt_esdc1a
  SOURCES Esdc1aEnzyme.cpp
  HEADERS Esdc1a.hpp Esdc1aData.hpp
  LINK_LIBRARIES
    PRIVATE
    $<BUILD_INTERFACE:GridKit::enzyme>
    PUBLIC
    GridKit::emt_core)

target_link_libraries(
  emt_components
  INTERFACE GridKit::emt_esdc1a)
