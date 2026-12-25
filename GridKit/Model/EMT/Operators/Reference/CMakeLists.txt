if(GRIDKIT_ENABLE_ENZYME)
  add_subdirectory(Pll)
  add_subdirectory(Pmu)
endif()

install(FILES ThreePhase.hpp DESTINATION include/GridKit/Model/EMT/Operators/Reference)
