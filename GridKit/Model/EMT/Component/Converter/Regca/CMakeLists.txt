gridkit_add_library(
  emt_regca
  SOURCES RegcaEnzyme.cpp
  HEADERS Regca.hpp RegcaData.hpp
  LINK_LIBRARIES
    PRIVATE
    $<BUILD_INTERFACE:GridKit::enzyme>
    PUBLIC
    GridKit::emt_core)

target_link_libraries(
  emt_components
  INTERFACE GridKit::emt_regca)
