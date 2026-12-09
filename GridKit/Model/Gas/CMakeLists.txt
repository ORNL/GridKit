add_subdirectory(Junction)
add_subdirectory(Reservoir)
add_subdirectory(Compressor)
add_subdirectory(Pipe)
add_subdirectory(Injection)

install(FILES GasComponent.hpp PressureNode.hpp DESTINATION include/GridKit/Model/Gas)
