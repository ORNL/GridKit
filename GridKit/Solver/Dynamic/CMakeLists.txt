#

# [[
#  Author(s):
#    - Cameron Rutherford <cameron.rutherford@pnnl.gov>
#]]

set(_dynamic_solver_sources Ida.cpp ParallelVector.cpp)
set(_dynamic_solver_headers Ida.hpp DynamicSolver.hpp ParallelVector.hpp)
set(_dynamic_solver_libraries
    PUBLIC
    SUNDIALS::nvecserial
    PUBLIC
    SUNDIALS::idas
    PUBLIC
    GridKit::definitions
    PUBLIC
    GridKit::utilities_logger
    PUBLIC
    GridKit::sparse_matrix
    GridKit::dense_vector)

if(GRIDKIT_ENABLE_SUNDIALS_SPARSE)
  list(APPEND _dynamic_solver_sources BlockKlu.cpp)
  list(APPEND _dynamic_solver_headers BlockKlu.hpp)
  list(
    APPEND
    _dynamic_solver_libraries
    PUBLIC
    SUNDIALS::sunlinsolklu)
endif()

gridkit_add_library(
  solvers_dyn
  SOURCES ${_dynamic_solver_sources}
  HEADERS ${_dynamic_solver_headers}
  LINK_LIBRARIES ${_dynamic_solver_libraries})

if(GRIDKIT_ENABLE_MPI)
  if(GRIDKIT_ENABLE_SUNDIALS_SPARSE)
    target_sources(solvers_dyn PRIVATE DistributedSchur.cpp)
  endif()
  target_link_libraries(solvers_dyn PUBLIC GridKit::parallel SUNDIALS::nvecmpiplusx
                                           SUNDIALS::sunlinsolspgmr)
endif()

if(GRIDKIT_ENABLE_OPENMP)
  target_link_libraries(solvers_dyn PRIVATE OpenMP::OpenMP_CXX)
endif()

# PDAEStep creates IDA memory, whereas Ida.cpp requires IDAS for adjoints.
# IDA and IDAS export the same IDA* symbols but have incompatible memory layouts.
# Keep their dependencies separate so partition calls bind to the IDA backend.
if(GRIDKIT_ENABLE_SUNDIALS_PARTITIONED_DAE)
  set(_partitioned_solver_libraries)
  if(GRIDKIT_ENABLE_SUNDIALS_SPARSE)
    list(
      APPEND
      _partitioned_solver_libraries
      PUBLIC
      SUNDIALS::kinsol
      PUBLIC
      SUNDIALS::sunlinsolklu)
  endif()

  gridkit_add_library(
    solvers_partitioned
    SOURCES Partitioned.cpp Partitioned/ManyVectorKlu.cpp
    HEADERS Partitioned.hpp
    LINK_LIBRARIES
      ${_partitioned_solver_libraries}
      PUBLIC
      SUNDIALS::ida
      PUBLIC
      SUNDIALS::arkode
      PUBLIC
      SUNDIALS::nvecserial
      PUBLIC
      SUNDIALS::nvecmanyvector
      PUBLIC
      SUNDIALS::sunlinsolspgmr
      PUBLIC
      SUNDIALS::sunmatrixsparse
      PUBLIC
      GridKit::definitions
      PUBLIC
      GridKit::utilities_logger
      PUBLIC
      GridKit::sparse_matrix
      GridKit::dense_vector)
endif()

if(GRIDKIT_ENABLE_RESOLVE)
  gridkit_add_library(
    rosenbrock
    SOURCES Rosenbrock.cpp RosenbrockTableaus.cpp
    HEADERS Rosenbrock.hpp
            Native/ErrorNorm.hpp
            Native/StepControl.hpp
            Native/StepController.hpp
    LINK_LIBRARIES
      PRIVATE
      ReSolve::ReSolve
      PUBLIC
      GridKit::dense_vector
      PUBLIC
      GridKit::definitions
      PUBLIC
      GridKit::utilities_logger
      PUBLIC
      GridKit::sparse_matrix)
endif()

add_subdirectory(Native)
