gridkit_add_library(
  emt_repca
  SOURCES RepcaEnzyme.cpp
  HEADERS Repca.hpp RepcaData.hpp
  LINK_LIBRARIES
    PRIVATE
    $<BUILD_INTERFACE:GridKit::enzyme>
    PUBLIC
    GridKit::emt_core)

target_link_libraries(
  emt_components
  INTERFACE GridKit::emt_repca)
