if(GRIDKIT_ENABLE_ENZYME)
  add_library(optimal_power_flow_components INTERFACE)
  add_library(optimal_power_flow_components_dependency_tracking INTERFACE)

  gridkit_add_library(
    optimal_power_flow_core
    INTERFACE_TARGET
    HEADERS BusBase.hpp
            Component.hpp
            ComponentData.hpp
            CooBuffer.hpp
    LINK_LIBRARIES
      INTERFACE
      GridKit::definitions
      INTERFACE
      GridKit::Utilities
      INTERFACE
      GridKit::dense_vector
      INTERFACE
      GridKit::sparse_matrix
      INTERFACE
      GridKit::signals_core
      INTERFACE
      GridKit::utilities_logger)

  gridkit_add_library(
    optimal_power_flow_data
    SOURCES SystemModelData.cpp
    HEADERS SystemModelData.hpp
    LINK_LIBRARIES PUBLIC GridKit::optimal_power_flow_core
    INCLUDE_DIRECTORIES PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

  target_link_libraries(optimal_power_flow_components INTERFACE GridKit::optimal_power_flow_core
                                                                GridKit::signals)
  target_link_libraries(
    optimal_power_flow_components_dependency_tracking
    INTERFACE GridKit::optimal_power_flow_core GridKit::signals_dependency_tracking)

  add_subdirectory(Branch)
  add_subdirectory(Bus)
  add_subdirectory(Generator)
  add_subdirectory(Load)
  add_subdirectory(PhasorSteadyState)

  add_library(GridKit::optimal_power_flow_components ALIAS optimal_power_flow_components)
  add_library(GridKit::optimal_power_flow_components_dependency_tracking ALIAS
              optimal_power_flow_components_dependency_tracking)

  gridkit_add_library(
    optimal_power_flow_systemmodel
    SOURCES SystemModelEnzyme.cpp
    HEADERS SystemModel.hpp
    LINK_LIBRARIES
      PUBLIC
      GridKit::optimal_power_flow_components
      PUBLIC
      GridKit::optimal_power_flow_data
      PUBLIC
      GridKit::dense_vector
      PUBLIC
      GridKit::sparse_matrix)

  gridkit_add_library(
    optimal_power_flow_systemmodel_dependency_tracking
    SOURCES SystemModelDependencyTracking.cpp
    HEADERS SystemModel.hpp
    LINK_LIBRARIES
      PUBLIC
      GridKit::optimal_power_flow_components_dependency_tracking
      PUBLIC
      GridKit::optimal_power_flow_data
      PUBLIC
      GridKit::dense_vector
      PUBLIC
      GridKit::sparse_matrix)

  install(TARGETS optimal_power_flow_components optimal_power_flow_components_dependency_tracking
          EXPORT gridkit-targets)
endif()
