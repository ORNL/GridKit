gridkit_add_library(
  emt_load_pq
  SOURCES LoadPQEnzyme.cpp
  HEADERS LoadPQ.hpp LoadPQData.hpp
  LINK_LIBRARIES
    PRIVATE
    $<BUILD_INTERFACE:GridKit::enzyme>
    PUBLIC
    GridKit::emt_core)

target_link_libraries(
  emt_components
  INTERFACE GridKit::emt_load_pq)
