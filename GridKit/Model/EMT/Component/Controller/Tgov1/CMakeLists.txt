gridkit_add_library(
  emt_tgov1
  SOURCES Tgov1Enzyme.cpp
  HEADERS Tgov1.hpp Tgov1Data.hpp
  LINK_LIBRARIES
    PRIVATE
    $<BUILD_INTERFACE:GridKit::enzyme>
    PUBLIC
    GridKit::emt_core)

target_link_libraries(
  emt_components
  INTERFACE GridKit::emt_tgov1)
