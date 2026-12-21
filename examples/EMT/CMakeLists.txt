add_subdirectory(ReintegrateRLC)
add_subdirectory(Toy)
add_subdirectory(TransientSimulation)

if(GRIDKIT_ENABLE_ENZYME)
  add_subdirectory(MARSPittsburg)
  add_subdirectory(ReintegratePV)
  add_subdirectory(XFC15)
endif()
