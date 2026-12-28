gridkit_add_library(
  emt_hygov
  SOURCES HygovEnzyme.cpp
  HEADERS Hygov.hpp HygovData.hpp
  LINK_LIBRARIES
    PRIVATE
    $<BUILD_INTERFACE:GridKit::enzyme>
    PUBLIC
    GridKit::emt_core)

target_link_libraries(
  emt_components
  INTERFACE GridKit::emt_hygov)
