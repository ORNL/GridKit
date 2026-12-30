add_executable(TransientSimulation TransientSimulation.cpp)
target_link_libraries(
  TransientSimulation
  PUBLIC GridKit::emt_systemmodel
         GridKit::solvers_dyn
         GridKit::Utilities
         GridKit::testing)
target_include_directories(
  TransientSimulation
  PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include)

install(
  TARGETS TransientSimulation
  EXPORT gridkit-targets
  RUNTIME)

add_executable(PartitionTexasTD PartitionTexasTD.cpp VerifyTexasTD.cpp)
target_link_libraries(
  PartitionTexasTD
  PRIVATE GridKit::emt_systemmodel)
target_include_directories(
  PartitionTexasTD
  PRIVATE ${GRIDKIT_THIRD_PARTY_DIR}/nlohmann-json/include ${PROJECT_SOURCE_DIR})
if(GRIDKIT_ENABLE_OPENMP)
  target_link_libraries(PartitionTexasTD PRIVATE OpenMP::OpenMP_CXX)
endif()
install(TARGETS PartitionTexasTD RUNTIME)

add_executable(ExtractMonitor ExtractMonitor.cpp)
install(TARGETS ExtractMonitor RUNTIME)
