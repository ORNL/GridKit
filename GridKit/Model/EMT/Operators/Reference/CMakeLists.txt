if(GRIDKIT_ENABLE_ENZYME)
  add_subdirectory(Park)
  add_subdirectory(Pll)
  add_subdirectory(Pmu)
endif()
add_subdirectory(Signal)

install(FILES ThreePhase.hpp DESTINATION include/GridKit/Model/EMT/Operators/Reference)
