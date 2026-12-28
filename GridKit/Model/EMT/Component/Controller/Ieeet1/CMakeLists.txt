gridkit_add_library(
  emt_ieeet1
  SOURCES Ieeet1Enzyme.cpp
  HEADERS Ieeet1.hpp Ieeet1Data.hpp
  LINK_LIBRARIES
    PRIVATE
    $<BUILD_INTERFACE:GridKit::enzyme>
    PUBLIC
    GridKit::emt_core)

target_link_libraries(
  emt_components
  INTERFACE GridKit::emt_ieeet1)
