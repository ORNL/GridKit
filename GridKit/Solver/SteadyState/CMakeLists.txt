#

# [[
#  Author(s):
#    - Cameron Rutherford <cameron.rutherford@pnnl.gov>
#]]

gridkit_add_library(
  solvers_steady
  SOURCES Kinsol.cpp
  HEADERS Kinsol.hpp SteadyStateSolver.hpp
  LINK_LIBRARIES PUBLIC SUNDIALS::kinsol GridKit::dense_vector)

if(GRIDKIT_ENABLE_SUNDIALS_SPARSE)
  target_link_libraries(solvers_steady PUBLIC SUNDIALS::sunlinsolklu GridKit::sparse_matrix)
endif()
