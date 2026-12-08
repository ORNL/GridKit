# [[
#  Author(s):
#    - Nicholson Koukpaizan <koukpaizannk@ornl.gov>
#]]

add_executable(test_enzyme runEnzymeTests.cpp)
target_compile_options(test_enzyme PUBLIC -mllvm -enzyme-auto-sparsity=1)
target_link_libraries(
  test_enzyme
  GridKit::sparse_matrix
  GridKit::testing
  ClangEnzymeFlags)

add_test(NAME EnzymeTest COMMAND $<TARGET_FILE:test_enzyme>)

install(TARGETS test_enzyme RUNTIME DESTINATION bin)

if(GRIDKIT_GPU_LANGUAGE)
  add_executable(test_enzyme_gpu runEnzymeGpuTests.cpp)
  set_source_files_properties(runEnzymeGpuTests.cpp PROPERTIES LANGUAGE ${GRIDKIT_GPU_LANGUAGE})
  target_link_libraries(test_enzyme_gpu GridKit::definitions GridKit::testing ClangEnzymeFlags)

  add_test(NAME EnzymeGpuTest COMMAND $<TARGET_FILE:test_enzyme_gpu>)

  install(TARGETS test_enzyme_gpu RUNTIME DESTINATION bin)
endif()
