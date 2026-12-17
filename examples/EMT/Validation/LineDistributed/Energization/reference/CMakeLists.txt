foreach(case IN LISTS cases)
  gridkit_example_add_file(${case}.v.ref.csv)
  gridkit_example_add_file(${case}.i.ref.csv)
endforeach()
