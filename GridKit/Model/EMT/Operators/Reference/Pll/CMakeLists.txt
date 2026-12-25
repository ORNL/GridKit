gridkit_add_library(
  emt_pll
  SOURCES PllEnzyme.cpp
  HEADERS Pll.hpp PllData.hpp PllEquations.hpp
  LINK_LIBRARIES
    PRIVATE
    ClangEnzymeFlags
    PUBLIC
    GridKit::emt_bus
  COMPILE_OPTIONS
    PRIVATE
    -mllvm
    -enzyme-auto-sparsity=1
    -fno-math-errno)

target_link_libraries(
  emt_components
  INTERFACE GridKit::emt_pll)
