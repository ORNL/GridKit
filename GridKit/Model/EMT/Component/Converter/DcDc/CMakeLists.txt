gridkit_add_library(
  emt_dcdc
  SOURCES DcDcEnzyme.cpp
  HEADERS DcDc.hpp DcDcData.hpp
  LINK_LIBRARIES
    PRIVATE
    ClangEnzymeFlags
    PUBLIC
    GridKit::emt_bus
    GridKit::emt_pwm
  COMPILE_OPTIONS
    PRIVATE
    -mllvm
    -enzyme-auto-sparsity=1
    -fno-math-errno)

target_link_libraries(
  emt_components
  INTERFACE GridKit::emt_dcdc)
