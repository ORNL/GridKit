/**
 * @file ModelLibraryTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief System test of the PowerWorld model library in ModelLibrary.case.json.
 */

#pragma once

#include <algorithm>
#include <stdexcept>
#include <string_view>
#include <vector>

#include <GridKit/AutomaticDifferentiation/DependencyTracking/Variable.hpp>
#include <GridKit/Definitions.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/Bus.hpp>
#include <GridKit/Model/PhasorDynamics/DeviceLibrary.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/TGOV1D/Tgov1d.hpp>
#include <GridKit/Model/PhasorDynamics/Load/CIM6/Cim6.hpp>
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

      /// Bound on the absolute initial residual.
      static constexpr RealT residual_tol = static_cast<RealT>(1.0e-10);

      /// Bound on the relative Jacobian difference.
      static constexpr RealT jacobian_tol = static_cast<RealT>(1.0e-11);

      ModelLibraryTests()
        : data_(PhasorDynamics::parseSystemModelData("ModelLibrary.case.json"))
      {
        PhasorDynamics::applyState("ModelLibrary.state.json", data_);
      }

      /// Each instance has a complete operating point, including disconnected ports.
      TestOutcome operatingPoint()
      {
        TestStatus success = true;
        for (const auto& device : data_.devices)
        {
          const auto& manifest  = PhasorDynamics::findManifest(device.device_class);
          success              *= device.initial_values.size() == manifest.initial_values.size();
          success              *= std::ranges::all_of(device.initial_values, [](const auto& value)
                                         { return value.has_value(); });
        }

        using Initial = PhasorDynamics::Governor::Tgov1dInitialValues;
        auto data     = device("Tgov1d");
        data.initial_values[static_cast<size_t>(Initial::pmech)].reset();
        bool rejected = false;
        try
        {
          PhasorDynamics::Governor::Tgov1d<ScalarT, IdxT> governor(PhasorDynamics::Governor::TGOV1D_MANIFEST.view(data));
        }
        catch (const std::invalid_argument&)
        {
          rejected = true;
        }
        success *= rejected;
        return success.report(__func__);
      }

      /// An offline motor needs no rating inferred from terminal power.
      TestOutcome outOfService()
      {
        TestStatus success                                            = true;
        using Initial                                                 = PhasorDynamics::Cim6InitialValues;
        auto data                                                     = device("Cim6");
        data.initial_values[static_cast<size_t>(Initial::in_service)] = false;
        data.initial_values[static_cast<size_t>(Initial::ir)]         = 0.0;
        data.initial_values[static_cast<size_t>(Initial::ii)]         = 0.0;

        PhasorDynamics::Bus<ScalarT, IdxT>  bus(ScalarT{1}, ScalarT{0});
        PhasorDynamics::Cim6<ScalarT, IdxT> motor(PhasorDynamics::CIM6_MANIFEST.view(data));
        motor.getBusPorts().template get<PhasorDynamics::Cim6Buses::bus>().connect(&bus);

        success *= bus.allocate() == 0;
        success *= bus.initialize() == 0;
        success *= motor.allocate() == 0;
        success *= motor.initialize() == 0;
        success *= motor.tagDifferentiable() == 0;
        motor.gather();
        success *= motor.evaluateResidual() == 0;
        for (IdxT j = 0; j < motor.size(); ++j)
        {
          success *= !motor.tag()[static_cast<size_t>(j)];
          success *= isEqual(motor.getResidual().getData()[j], ScalarT{0}, residual_tol);
        }
        for (IdxT j = 0; j < motor.couplingSize(); ++j)
        {
          success *= isEqual(motor.getCouplingResidual().getData()[j], ScalarT{0}, residual_tol);
        }

        return success.report(__func__);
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

        auto rows = MapFromCsr(system.getCsrJacobian());

        // Reuse the sparsity pattern with different state values and a nonzero
        // derivative coefficient. Both paths must refresh their coupled inputs.
        system.updateTime(0.1, 2.0);
        using Internal                                              = PhasorDynamics::Governor::Tgov1dInternalVariables;
        auto* governor                                              = system.getComponent(device("Tgov1d").label());
        governor->y().getData()[static_cast<size_t>(Internal::PV)] += 1.0e-3;
        governor->y().setDataUpdated();
        system.y().setDataUpdated();
        success *= system.evaluateResidual() == 0;
        success *= system.evaluateJacobian() == 0;

        auto shifted = MapFromCsr(system.getCsrJacobian());
        rows.insert(rows.end(), shifted.begin(), shifted.end());
        return rows;
      }

      const typename DataT::DeviceT& device(std::string_view name) const
      {
        const auto it = std::ranges::find(data_.devices, name, &DataT::DeviceT::device_class);
        if (it == data_.devices.end())
        {
          throw std::logic_error("Missing device in ModelLibrary.case.json");
        }
        return *it;
      }

      DataT data_;
    };
  } // namespace Testing
} // namespace GridKit
