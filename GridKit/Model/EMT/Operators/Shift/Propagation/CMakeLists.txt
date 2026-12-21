gridkit_add_library(
  emt_propagation
  SOURCES PropagationDependencyTracking.cpp
  HEADERS Propagation.hpp PropagationData.hpp
  LINK_LIBRARIES
    PUBLIC
    GridKit::emt_vector_fit
    PUBLIC
    GridKit::emt_signal
    PUBLIC
    GridKit::emt_delay)
