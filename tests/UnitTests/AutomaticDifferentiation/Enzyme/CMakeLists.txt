# [[
#  Author(s):
#    - Nicholson Koukpaizan <koukpaizannk@ornl.gov>
#]]

add_executable(test_enzyme runEnzymeTests.cpp)
target_link_libraries(
  test_enzyme
  GridKit::sparse_matrix
  GridKit::testing
  GridKit::enzyme)

add_test(NAME EnzymeTest COMMAND $<TARGET_FILE:test_enzyme>)

install(TARGETS test_enzyme RUNTIME DESTINATION bin)
