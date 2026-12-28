gridkit_add_library(
  emt_exst1pti
  SOURCES Exst1PtiEnzyme.cpp
  HEADERS Exst1Pti.hpp Exst1PtiData.hpp
  LINK_LIBRARIES
    PRIVATE
    $<BUILD_INTERFACE:GridKit::enzyme>
    PUBLIC
    GridKit::emt_core)

target_link_libraries(
  emt_components
  INTERFACE GridKit::emt_exst1pti)
