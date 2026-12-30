# The governor of this example differentiates its residuals with Enzyme
if(GRIDKIT_ENABLE_ENZYME)
  add_executable(CustomComponent CustomComponent.cpp)
  target_link_libraries(CustomComponent PRIVATE GridKit::phasor_dynamics_systemmodel
                                                GridKit::solvers_dyn GridKit::enzyme)
  install(TARGETS CustomComponent RUNTIME DESTINATION bin)

  gridkit_example_add_file(CustomComponent.case.json)
  gridkit_example_add_file(CustomComponent.state.json)

  add_test(
    NAME CustomComponent
    COMMAND CustomComponent
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
endif()
