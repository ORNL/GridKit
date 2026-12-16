add_executable(test_gas_junction ThreePipeJunction.cpp)
target_link_libraries(
  test_gas_junction
  PRIVATE GridKit::gas_systemmodel
          GridKit::gas_systemmodel_dependency_tracking
          GridKit::solvers_dyn
          GridKit::testing)

set(_case_dir ${CMAKE_SOURCE_DIR}/cases/Gas/Toy)
configure_file(${_case_dir}/ThreePipeJunction.case.json ThreePipeJunction.case.json COPYONLY)
configure_file(${_case_dir}/ThreePipeJunction.state.json ThreePipeJunction.state.json COPYONLY)

add_test(NAME GasThreePipeJunction COMMAND test_gas_junction)

install(TARGETS test_gas_junction)
install(FILES ${_case_dir}/ThreePipeJunction.case.json ${_case_dir}/ThreePipeJunction.state.json
        DESTINATION share/gridkit/tests/Gas)

add_executable(test_gas_system SystemModel.cpp)
target_link_libraries(
  test_gas_system
  PRIVATE GridKit::gas_systemmodel GridKit::gas_systemmodel_dependency_tracking GridKit::testing)

add_test(NAME GasOnePipeFast COMMAND test_gas_system ${_case_dir}/OnePipeFast)
if(GRIDKIT_ENABLE_ENZYME)
  foreach(_case Texas7k Texas7kCoupled)
    add_test(
      NAME Gas${_case}Jacobian
      COMMAND test_gas_system ${CMAKE_SOURCE_DIR}/cases/Gas/${_case}/${_case})
  endforeach()
endif()
