gridkit_add_library(
  emt_transformer
  SOURCES TransformerEnzyme.cpp
  HEADERS Transformer.hpp TransformerData.hpp
  LINK_LIBRARIES
    PRIVATE
    $<BUILD_INTERFACE:GridKit::enzyme>
    PUBLIC
    GridKit::emt_core)

target_link_libraries(
  emt_components
  INTERFACE GridKit::emt_transformer)
