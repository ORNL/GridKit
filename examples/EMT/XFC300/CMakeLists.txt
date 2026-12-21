gridkit_example_add_file(${CMAKE_SOURCE_DIR}/cases/EMT/XFC300/XFC300.case.json)
gridkit_example_add_file(${CMAKE_SOURCE_DIR}/cases/EMT/XFC300/XFC300.state.json)

foreach(
  scenario IN
  ITEMS OneCycle
        SteadyState
        PowerStep
        LineToLineFault)
  gridkit_example_add_file(XFC300.${scenario}.solver.json)
endforeach()
