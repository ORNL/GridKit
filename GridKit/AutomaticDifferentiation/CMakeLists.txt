install(FILES DependencyTracking/Variable.hpp DependencyTracking/VariableImplementation.hpp
              DependencyTracking/VariableOperators.hpp
        DESTINATION include/GridKit/AutomaticDifferentiation/DependencyTracking)

if(GRIDKIT_ENABLE_ENZYME)
  install(
    FILES Enzyme/DgDx.hpp
          Enzyme/EnzymeDefinitions.hpp
          Enzyme/LowerSparseStorage.hpp
          Enzyme/ModelWrappers.hpp
    DESTINATION include/GridKit/AutomaticDifferentiation/Enzyme)
endif()
