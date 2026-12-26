if(GRIDKIT_ENABLE_ENZYME AND GRIDKIT_ENABLE_IPOPT)
  add_executable(StabilizerTuning StabilizerTuning.cpp)
  target_link_libraries(
    StabilizerTuning
    PUBLIC GridKit::phasor_dynamics_systemmodel
           GridKit::solvers_dyn
           GridKit::solvers_opt_steady
           GridKit::testing
           GridKit::utilities_cli_args)
  target_include_directories(
    StabilizerTuning PRIVATE ${PROJECT_SOURCE_DIR}/application/PhasorDynamics
                             ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)
  if(GRIDKIT_ENABLE_OPENMP)
    target_link_libraries(StabilizerTuning PUBLIC OpenMP::OpenMP_CXX)
  endif()
  # Fortran linker needed to link to HSL solvers
  set_property(TARGET StabilizerTuning PROPERTY LINKER_LANGUAGE Fortran)
  install(TARGETS StabilizerTuning RUNTIME DESTINATION bin)

  add_subdirectory(ACTIVSg2000)
  add_subdirectory(IEEE39)
endif()
