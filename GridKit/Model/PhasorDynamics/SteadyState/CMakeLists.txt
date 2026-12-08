gridkit_add_library(
  phasor_dynamics_steady_state
  SOURCES SteadyState.cpp
          Solve.cpp
          ../Branch/BranchSteadyState.cpp
          ../SynchronousMachine/GENROU/GenrouSteadyState.cpp
          ../Governor/Tgov1/Tgov1SteadyState.cpp
  HEADERS SteadyState.hpp
  LINK_LIBRARIES
    PUBLIC
    GridKit::phasor_dynamics_systemmodel
    PRIVATE
    GridKit::solvers_steady)
