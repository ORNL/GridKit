gridkit_add_library(
  phasor_dynamics_steady_state
  SOURCES SteadyState.cpp Devices.cpp Solve.cpp
  HEADERS SteadyState.hpp
  LINK_LIBRARIES
    PUBLIC
    GridKit::phasor_dynamics_systemmodel
    PRIVATE
    GridKit::solvers_steady
    ClangEnzymeFlags
  INCLUDE_DIRECTORIES PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include
  COMPILE_OPTIONS PRIVATE -fno-math-errno)
