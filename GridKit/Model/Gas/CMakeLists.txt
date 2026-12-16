add_subdirectory(Junction)
add_subdirectory(Pipe)
add_subdirectory(Reservoir)

install(FILES Node.hpp DESTINATION include/GridKit/Model/Gas)

gridkit_add_library(
  gas_systemmodel
  SOURCES SystemModel.cpp SystemModelData.cpp
  HEADERS SystemModel.hpp SystemModelData.hpp
  LINK_LIBRARIES
    PUBLIC
    GridKit::phasor_dynamics_systemmodel
    GridKit::gas_junction
    GridKit::gas_pipe
    GridKit::gas_reservoir
  INCLUDE_DIRECTORIES PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

gridkit_add_library(
  gas_systemmodel_dependency_tracking
  SOURCES SystemModelDependencyTracking.cpp
  LINK_LIBRARIES
    PUBLIC
    GridKit::phasor_dynamics_systemmodel_dependency_tracking
    GridKit::gas_junction_dependency_tracking
    GridKit::gas_pipe_dependency_tracking
    GridKit::gas_reservoir_dependency_tracking)
