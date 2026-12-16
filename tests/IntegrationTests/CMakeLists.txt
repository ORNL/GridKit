if(TARGET SUNDIALS::idas)
  add_subdirectory(Gas)
endif()

add_subdirectory(PhasorDynamics)
