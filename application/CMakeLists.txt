if(TARGET SUNDIALS::idas OR TARGET SUNDIALS::kinsol)
  add_subdirectory(PhasorDynamics)
endif()
