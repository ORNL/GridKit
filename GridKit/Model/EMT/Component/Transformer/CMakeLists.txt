gridkit_add_library(
  emt_transformer
  SOURCES TransformerEnzyme.cpp
  HEADERS Transformer.hpp TransformerCore.hpp TransformerData.hpp
  LINK_LIBRARIES
    PUBLIC
    GridKit::emt_bus
    PRIVATE
    ClangEnzymeFlags
  COMPILE_OPTIONS
    PRIVATE
    -mllvm
    -enzyme-auto-sparsity=1
    -fno-math-errno)

target_link_libraries(
  emt_components
  INTERFACE GridKit::emt_transformer)
