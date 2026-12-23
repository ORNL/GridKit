gridkit_example_add_file(${CMAKE_SOURCE_DIR}/cases/EMT/XFC300/XFC300.case.json)
gridkit_example_add_file(${CMAKE_SOURCE_DIR}/cases/EMT/XFC300/XFC300.state.json)
gridkit_example_add_file(${CMAKE_SOURCE_DIR}/cases/EMT/XFC300/XFC300.Grouped.case.json)
gridkit_example_add_file(${CMAKE_SOURCE_DIR}/cases/EMT/XFC300/XFC300.Grouped.state.json)
gridkit_example_add_file(${CMAKE_SOURCE_DIR}/cases/EMT/XFC300/XFC300.Bergeron.case.json)
gridkit_example_add_file(${CMAKE_SOURCE_DIR}/cases/EMT/XFC300/XFC300.Bergeron.state.json)
gridkit_example_add_file(${CMAKE_SOURCE_DIR}/cases/EMT/XFC300/XFC300.Fault.case.json)
gridkit_example_add_file(${CMAKE_SOURCE_DIR}/cases/EMT/XFC300/XFC300.Fault.state.json)
add_subdirectory(reference)

foreach(
  scenario IN
  ITEMS OneCycle
        Grouped
        SteadyState
        PowerStep
        LineToLineFault)
  gridkit_example_add_file(XFC300.${scenario}.solver.json)
endforeach()
