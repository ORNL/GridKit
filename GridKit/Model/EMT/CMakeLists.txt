add_library(emt_components INTERFACE)

gridkit_add_library(
  emt_core
  INTERFACE_TARGET
  HEADERS BusBase.hpp
          BusPorts.hpp
          Component.hpp
          ComponentData.hpp
          Saturation.hpp
          InitialValue.hpp
          Device.hpp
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
    GridKit::signals
    INTERFACE
    GridKit::utilities_logger)

target_link_libraries(
  emt_components
  INTERFACE GridKit::emt_core)

if(GRIDKIT_ENABLE_ENZYME)
  install(FILES ComponentEnzyme.hpp DESTINATION include/GridKit/Model/EMT)
endif()

add_subdirectory(Bus)
add_subdirectory(Component)
add_subdirectory(Operators)

add_library(GridKit::emt_components ALIAS emt_components)

gridkit_add_library(
  emt_systemmodel
  SOURCES SystemModel.cpp SystemModelData.cpp CaseReader.cpp
  HEADERS SystemModel.hpp
          CaseReader.hpp
          SystemModelData.hpp
          ComponentRegistry.hpp
          DeviceData.hpp
  LINK_LIBRARIES
    PUBLIC
    GridKit::emt_components
    PUBLIC
    GridKit::dense_vector
    PUBLIC
    GridKit::sparse_matrix
  INCLUDE_DIRECTORIES PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

if(GRIDKIT_ENABLE_MPI)
  target_link_libraries(emt_systemmodel PUBLIC GridKit::parallel)
endif()

if(GRIDKIT_ENABLE_OPENMP)
  target_link_libraries(emt_systemmodel PUBLIC OpenMP::OpenMP_CXX)
endif()

install(TARGETS emt_components EXPORT gridkit-targets)
