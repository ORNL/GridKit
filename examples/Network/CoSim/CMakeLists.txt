foreach(_target CoSimClient CoSimServer)
  add_executable(${_target} ${_target}.cpp)
  target_link_libraries(
    ${_target}
    PRIVATE GridKit::phasor_dynamics_systemmodel
            GridKit::solvers_dyn
            GridKit::testing
            GridKit::Utilities
            cppzmq)
  target_include_directories(
    ${_target} PRIVATE ${PROJECT_SOURCE_DIR}/application/PhasorDynamics
                       ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/single_include)
  install(
    TARGETS ${_target}
    EXPORT gridkit-targets
    RUNTIME)
endforeach()

if(UNIX)
  find_package(Threads REQUIRED)
  target_compile_definitions(CoSimClient PRIVATE GRIDKIT_COSIM_ARCADE)
  target_link_libraries(CoSimClient PRIVATE Threads::Threads)
  if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
    target_link_libraries(CoSimClient PRIVATE rt)
  endif()
endif()

function(
  add_cosim_test
  name
  server
  client)
  add_test(
    NAME ${name}
    COMMAND
      sh -c
      "'$<TARGET_FILE:CoSimServer>' ${server}.solver.json & pid=$!; '$<TARGET_FILE:CoSimClient>' ${client}.solver.json || { kill $pid; exit 1; }; wait $pid"
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
  set_tests_properties(${name} PROPERTIES TIMEOUT 60)
endfunction()

add_subdirectory(TwoBus)
add_subdirectory(ThreeBus)
add_subdirectory(IEEE39)
