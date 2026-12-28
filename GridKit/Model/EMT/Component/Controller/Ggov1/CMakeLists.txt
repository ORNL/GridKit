gridkit_add_library(
  emt_ggov1
  SOURCES Ggov1Enzyme.cpp
  HEADERS Ggov1.hpp Ggov1Data.hpp
  LINK_LIBRARIES
    PRIVATE
    $<BUILD_INTERFACE:GridKit::enzyme>
    PUBLIC
    GridKit::emt_core)

target_link_libraries(
  emt_components
  INTERFACE GridKit::emt_ggov1)
