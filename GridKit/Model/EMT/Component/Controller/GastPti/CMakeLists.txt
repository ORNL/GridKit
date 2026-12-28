gridkit_add_library(
  emt_gastpti
  SOURCES GastPtiEnzyme.cpp
  HEADERS GastPti.hpp GastPtiData.hpp
  LINK_LIBRARIES
    PRIVATE
    $<BUILD_INTERFACE:GridKit::enzyme>
    PUBLIC
    GridKit::emt_core)

target_link_libraries(
  emt_components
  INTERFACE GridKit::emt_gastpti)
