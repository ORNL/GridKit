gridkit_add_library(
  emt_controllers
  SOURCES ControllerEnzyme.cpp
  HEADERS Controller.hpp
          CurrentControl/CurrentControl.hpp
          DcLinkControl/DcLinkControl.hpp
          DcPowerControl/DcPowerControl.hpp
          Esdc1a.hpp
          Esst1a.hpp
          Esst4b.hpp
          Exst1Pti.hpp
          GastPti.hpp
          Ggov1.hpp
          Hygov.hpp
          Ieeeg1.hpp
          Ieeest.hpp
          Ieeet1.hpp
          MmcControl/MmcControl.hpp
          Mppt/Mppt.hpp
          Reeca.hpp
          Reecb.hpp
          Repca.hpp
          SexsPti.hpp
          Tgov1.hpp
  LINK_LIBRARIES
    PRIVATE
    ClangEnzymeFlags
    PUBLIC
    GridKit::emt_core
  COMPILE_OPTIONS
    PRIVATE
    -mllvm
    -enzyme-auto-sparsity=1
    -fno-math-errno)

target_link_libraries(
  emt_components
  INTERFACE GridKit::emt_controllers)
