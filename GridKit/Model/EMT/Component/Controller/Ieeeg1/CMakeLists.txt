gridkit_add_library(
  emt_ieeeg1
  SOURCES Ieeeg1Enzyme.cpp
  HEADERS Ieeeg1.hpp Ieeeg1Data.hpp
  LINK_LIBRARIES
    PRIVATE
    $<BUILD_INTERFACE:GridKit::enzyme>
    PUBLIC
    GridKit::emt_core)

target_link_libraries(
  emt_components
  INTERFACE GridKit::emt_ieeeg1)
