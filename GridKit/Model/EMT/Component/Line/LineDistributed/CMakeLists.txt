gridkit_add_library(
  emt_line_distributed
  SOURCES LineDistributedDependencyTracking.cpp
  HEADERS LineDistributed.hpp LineDistributedData.hpp
  LINK_LIBRARIES
    PUBLIC
    GridKit::emt_bus
    PUBLIC
    GridKit::emt_delay
    PUBLIC
    GridKit::emt_vector_fit)

target_link_libraries(
  emt_components
  INTERFACE GridKit::emt_line_distributed)
