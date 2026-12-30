# [[
#  Author(s):
#    - Cameron Rutherford <cameron.rutherford@pnnl.gov>
#]]

add_library(phasor_dynamics_components INTERFACE)
add_library(phasor_dynamics_components_dependency_tracking INTERFACE)

gridkit_add_library(
  phasor_dynamics_core
  INTERFACE_TARGET
  HEADERS BusBase.hpp
          Component.hpp
          ComponentData.hpp
          DeviceData.hpp
          DeviceManifest.hpp
          DeviceLibrary.hpp
          ModelData.hpp
          BusPorts.hpp
          BusPort.hpp
  LINK_LIBRARIES
    INTERFACE
    GridKit::definitions
    INTERFACE
    GridKit::Utilities
    INTERFACE
    GridKit::utilities_logger
    INTERFACE
    GridKit::dense_vector
    INTERFACE
    GridKit::sparse_matrix
    INTERFACE
    GridKit::signals_core)

target_link_libraries(
  phasor_dynamics_components
  INTERFACE GridKit::phasor_dynamics_core GridKit::signals)
target_link_libraries(
  phasor_dynamics_components_dependency_tracking
  INTERFACE GridKit::phasor_dynamics_core GridKit::signals_dependency_tracking)

# Each device provides plain, sparse AD and dependency-tracking instantiations.
function(gridkit_add_phasor_model target model)
  cmake_parse_arguments(
    MODEL
    "SIGNALS"
    ""
    ""
    ${ARGN})
  set(libraries PUBLIC GridKit::phasor_dynamics_core)
  set(tracking_libraries PUBLIC GridKit::phasor_dynamics_core)
  if(MODEL_SIGNALS)
    list(APPEND libraries GridKit::signals)
    list(APPEND tracking_libraries GridKit::signals_dependency_tracking)
  endif()

  set(source ${model}.cpp)
  if(GRIDKIT_ENABLE_ENZYME)
    set(source ${model}Enzyme.cpp)
    list(
      APPEND
      libraries
      PRIVATE
      $<BUILD_INTERFACE:GridKit::enzyme>)
  endif()

  gridkit_add_library(
    ${target}
    SOURCES ${source}
    HEADERS ${model}.hpp ${model}Data.hpp
    LINK_LIBRARIES ${libraries})
  gridkit_add_library(
    ${target}_dependency_tracking
    SOURCES ${model}DependencyTracking.cpp
    LINK_LIBRARIES ${tracking_libraries})

  target_link_libraries(phasor_dynamics_components INTERFACE GridKit::${target})
  target_link_libraries(phasor_dynamics_components_dependency_tracking
                        INTERFACE GridKit::${target}_dependency_tracking)
endfunction()

add_subdirectory(Branch)
add_subdirectory(Bus)
add_subdirectory(Controller)
add_subdirectory(Converter)
add_subdirectory(Exciter)
add_subdirectory(Governor)
add_subdirectory(Load)
add_subdirectory(Measurement)
add_subdirectory(Relay)
add_subdirectory(SignalSource)
add_subdirectory(Stabilizer)
add_subdirectory(SynchronousMachine)

add_library(GridKit::phasor_dynamics_components ALIAS phasor_dynamics_components)
add_library(GridKit::phasor_dynamics_components_dependency_tracking ALIAS
            phasor_dynamics_components_dependency_tracking)

if(GRIDKIT_ENABLE_ENZYME)
  set(_system_model_source SystemModelEnzyme.cpp)
else()
  set(_system_model_source SystemModel.cpp)
endif()

gridkit_add_library(
  phasor_dynamics_systemmodel
  SOURCES ${_system_model_source} SystemModelData.cpp DeviceLibrary.cpp
  HEADERS SystemModel.hpp SystemModelData.hpp
  LINK_LIBRARIES
    PUBLIC
    GridKit::phasor_dynamics_core
    PUBLIC
    GridKit::phasor_dynamics_components
  INCLUDE_DIRECTORIES PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

gridkit_add_library(
  phasor_dynamics_systemmodel_dependency_tracking
  SOURCES SystemModelDependencyTracking.cpp DeviceLibraryDependencyTracking.cpp
  HEADERS SystemModel.hpp
  LINK_LIBRARIES
    PUBLIC
    GridKit::phasor_dynamics_core
    PUBLIC
    GridKit::phasor_dynamics_components_dependency_tracking)

add_subdirectory(Partition)

install(TARGETS phasor_dynamics_components phasor_dynamics_components_dependency_tracking
        EXPORT gridkit-targets)
