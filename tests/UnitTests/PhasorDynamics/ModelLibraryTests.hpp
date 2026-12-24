/**
 * @file ModelLibraryTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief System test of the PowerWorld model library in ModelLibrary.case.json.
 */

#pragma once

#include <algorithm>
#include <vector>

#include <GridKit/AutomaticDifferentiation/DependencyTracking/Variable.hpp>
#include <GridKit/Definitions.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModel.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModelData.hpp>
#include <GridKit/Testing/TestHelpers.hpp>
#include <GridKit/Testing/Testing.hpp>
#include <GridKit/Utilities/MapFromCsr.hpp>

namespace GridKit
{
  namespace Testing
  {
    /// Each unit has its own bus, connected to the infinite bus by a branch.
    template <class scalar_type, typename index_type>
    class ModelLibraryTests
    {
    public:
      using ScalarT       = scalar_type;
      using IdxT          = index_type;
      using RealT         = typename PhasorDynamics::Component<ScalarT, IdxT>::RealT;
      using DataT         = PhasorDynamics::SystemModelData<RealT, IdxT>;
      using DependencyMap = DependencyTracking::Variable::DependencyMap;

      /// Bound on the initial residual, 6.0e-11 as measured
      static constexpr RealT residual_tol = static_cast<RealT>(1.0e-10);

      /// Bound on the relative Jacobian difference, 2.1e-12 as measured
      static constexpr RealT jacobian_tol = static_cast<RealT>(1.0e-11);

      ModelLibraryTests()
        : data_(PhasorDynamics::parseSystemModelData("ModelLibrary.case.json"))
      {
        PhasorDynamics::applyState("ModelLibrary.state.json", data_);
      }

      /// Every model initializes at rest from the state file.
      TestOutcome equilibrium()
      {
        TestStatus success = true;

        PhasorDynamics::SystemModel<ScalarT, IdxT> system(data_);

        success *= system.allocate() == 0;
        success *= system.initialize() == 0;
        success *= system.evaluateResidual() == 0;

        const auto* residual = system.getResidual().getData();
        for (IdxT row = 0; row < system.size(); ++row)
        {
          success *= isEqual(residual[row], static_cast<ScalarT>(0.0), residual_tol);
        }

        return success.report(__func__);
      }

#ifdef GRIDKIT_ENABLE_ENZYME
      /// Enzyme and dependency tracking give the same system Jacobian.
      TestOutcome jacobian()
      {
        TestStatus success = true;

        const auto enzyme     = systemJacobian<ScalarT>(success);
        const auto dependency = systemJacobian<DependencyTracking::Variable>(success);

        success *= enzyme.size() == dependency.size();
        for (size_t row = 0; row < std::min(enzyme.size(), dependency.size()); ++row)
        {
          success *= isEqual(dependency[row], enzyme[row], jacobian_tol);
        }

        return success.report(__func__);
      }
#endif

    private:
      template <typename value_type>
      std::vector<DependencyMap> systemJacobian(TestStatus& success) const
      {
        PhasorDynamics::SystemModel<value_type, IdxT> system(data_);

        success *= system.allocate() == 0;
        success *= system.initialize() == 0;
        success *= system.evaluateResidual() == 0;
        success *= system.evaluateJacobian() == 0;

        return MapFromCsr(system.getCsrJacobian());
      }

      DataT data_;
    };
  } // namespace Testing
} // namespace GridKit
