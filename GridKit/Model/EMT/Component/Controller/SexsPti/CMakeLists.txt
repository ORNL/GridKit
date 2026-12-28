gridkit_add_library(
  emt_sexspti
  SOURCES SexsPtiEnzyme.cpp
  HEADERS SexsPti.hpp SexsPtiData.hpp
  LINK_LIBRARIES
    PRIVATE
    $<BUILD_INTERFACE:GridKit::enzyme>
    PUBLIC
    GridKit::emt_core)

target_link_libraries(
  emt_components
  INTERFACE GridKit::emt_sexspti)
