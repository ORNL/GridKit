gridkit_add_library(
  parallel
  SOURCES Exchange.cpp
  HEADERS Exchange.hpp Balance.hpp Gather.hpp
  LINK_LIBRARIES PUBLIC MPI::MPI_CXX)
target_compile_definitions(parallel PUBLIC GRIDKIT_ENABLE_MPI)
