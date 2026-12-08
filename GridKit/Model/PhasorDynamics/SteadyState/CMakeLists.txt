gridkit_add_library(
  phasor_dynamics_steady_state
  SOURCES SteadyState.cpp
          Solve.cpp
          Specification.cpp
          ../Branch/BranchSteadyState.cpp
          ../SynchronousMachine/GENROU/GenrouSteadyState.cpp
          ../Governor/Tgov1/Tgov1SteadyState.cpp
          ../Exciter/SEXS-PTI/SexsPtiSteadyState.cpp
          ../Load/LoadZIP/LoadZIPSteadyState.cpp
          ../Load/LoadZ/LoadZSteadyState.cpp
          ../SignalSource/ConstantSignalSourceSteadyState.cpp
          ../SynchronousMachine/GENSAL/GensalSteadyState.cpp
          ../SynchronousMachine/GenClassical/GenClassicalSteadyState.cpp
          ../Governor/GASTPTI/GastPtiSteadyState.cpp
          ../Governor/HYGOV/HygovSteadyState.cpp
          ../Exciter/IEEET1/Ieeet1SteadyState.cpp
          ../Exciter/ESDC1A/Esdc1aSteadyState.cpp
          ../Stabilizer/IEEEST/IeeestSteadyState.cpp
          ../Converter/REGCA/RegcaSteadyState.cpp
          ../Controller/REECB/ReecbSteadyState.cpp
          ../Controller/REPCA/RepcaSteadyState.cpp
          ../Controller/TapController/TapControllerSteadyState.cpp
          ../SignalSource/FunctionSignalSourceSteadyState.cpp
  HEADERS SteadyState.hpp SteadyStateLayout.hpp SteadyStateEnzyme.hpp
  LINK_LIBRARIES
    PUBLIC
    GridKit::phasor_dynamics_systemmodel
    PRIVATE
    GridKit::solvers_steady
    ClangEnzymeFlags
  # The component drivers seed individual boundary columns and store COO
  # entries directly. Enzyme 16's optional loop sparsifier rejects reduced
  # machine equations with state-dependent derivatives.
  COMPILE_OPTIONS PRIVATE -fno-math-errno)
