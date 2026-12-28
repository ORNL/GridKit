gridkit_add_library(
  emt_reeca
  SOURCES ReecaEnzyme.cpp
  HEADERS Reeca.hpp ReecaData.hpp
  LINK_LIBRARIES
    PRIVATE
    $<BUILD_INTERFACE:GridKit::enzyme>
    PUBLIC
    GridKit::emt_core)

target_link_libraries(
  emt_components
  INTERFACE GridKit::emt_reeca)
