#pragma once

#include <iomanip>
#include <iostream>
#include <sstream>

#include <GridKit/AutomaticDifferentiation/DependencyTracking/Variable.hpp>
#include <GridKit/Definitions.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/Bus.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/BusInfinite.hpp>
#include <GridKit/Model/PhasorDynamics/Load/LoadZ/LoadZ.hpp>
#include <GridKit/Model/VariableMonitorController.hpp>
#include <GridKit/Testing/TestHelpers.hpp>
#include <GridKit/Testing/Testing.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>
#include <GridKit/Utilities/MapFromCsr.hpp>

namespace GridKit
{
  namespace Testing
  {
    using Log = ::GridKit::Utilities::Logger;

    template <class ScalarT, typename IdxT>
    class LoadZTests
    {
    public:
      using RealT = typename PhasorDynamics::Component<ScalarT, IdxT>::RealT;
      using DataT = PhasorDynamics::LoadZData<RealT, IdxT>;

      LoadZTests()  = default;
      ~LoadZTests() = default;

      TestOutcome constructor()
      {
        TestStatus success = true;

        auto* bus = new PhasorDynamics::Bus<ScalarT, IdxT>(1.0, 0.0);

        auto* load = new PhasorDynamics::LoadZ<ScalarT, IdxT>(DataT{});
        load->getBusPorts().template get<GridKit::PhasorDynamics::LoadZBuses::bus>().connect(bus);

        success *= (load != nullptr);

        if (load)
        {
          success *= (load->size() == 0);
          delete load;
        }

        auto                                 data = makeData();
        PhasorDynamics::LoadZ<ScalarT, IdxT> monitored_load(data);
        monitored_load.getBusPorts().template get<GridKit::PhasorDynamics::LoadZBuses::bus>().connect(bus);
        PhasorDynamics::Component<ScalarT, IdxT>& monitored_component  = monitored_load;
        success                                                       *= (monitored_component.getMonitor() != nullptr);

        delete bus;

        return success.report(__func__);
      }

      TestOutcome residual()
      {
        TestStatus success = true;

        RealT R{2.0}; ///< Load resistance
        RealT X{4.0}; ///< Load reactance

        ScalarT Vr{10.0}; ///< Bus real voltage
        ScalarT Vi{20.0}; ///< Bus imaginary voltage

        const ScalarT Ir{-5.0}; ///< Solution real current
        const ScalarT Ii{0.0};  ///< Solution imaginary current

        PhasorDynamics::BusInfinite<ScalarT, IdxT> bus(Vr, Vi);
        PhasorDynamics::LoadZ<ScalarT, IdxT>       load(loadZData(R, X));
        load.getBusPorts().template get<GridKit::PhasorDynamics::LoadZBuses::bus>().connect(&bus);

        LinearAlgebra::Vector<ScalarT, IdxT> h;
        h.resize(load.sizeCurrents());
        bus.bindCurrents(h);
        load.bindCurrents(h, 0);

        bus.allocate();
        load.allocate();

        bus.initialize();
        load.initialize();

        load.evaluateResidual();
        bus.evaluateResidual();

        success *= isEqual(bus.Ir(), Ir);
        success *= isEqual(bus.Ii(), Ii);

        return success.report(__func__);
      }

      TestOutcome jacobian()
      {
        TestStatus success = true;

        RealT R{2.0}; ///< Load resistance
        RealT X{4.0}; ///< Load reactance

        DependencyTracking::Variable Vr{10.0}; ///< Bus real voltage
        DependencyTracking::Variable Vi{20.0}; ///< Bus imaginary voltage

        PhasorDynamics::Bus<DependencyTracking::Variable, IdxT>   bus(Vr, Vi);
        PhasorDynamics::LoadZ<DependencyTracking::Variable, IdxT> load(loadZData(R, X));
        load.getBusPorts().template get<GridKit::PhasorDynamics::LoadZBuses::bus>().connect(&bus);

        LinearAlgebra::Vector<DependencyTracking::Variable, IdxT> h;
        h.resize(load.sizeCurrents());
        bus.bindCurrents(h);
        load.bindCurrents(h, 0);

        bus.allocate();
        load.allocate();

        for (size_t i = 0; i < bus.size(); ++i)
        {
          bus.setVariableIndex(i, i);
          bus.setResidualIndex(i, i);
        }

        bus.initialize(); //< Numbers the bus variables (even for y, odd for yp)
        load.initialize();

        load.evaluateResidual(); //< Tracks the current's dependence on the bus voltage

        // The load has no variables, so its Jacobian is its current's
        // dependence on the bus voltage. Fold the even (y) variable numbers
        // back to variable indices.
        auto ref = analyticalJacobian(R, X);
        for (size_t i = 0; i < ref.size(); ++i)
        {
          DependencyTracking::Variable::DependencyMap model_dependencies;
          for (const auto& [number, value] : h.getData()[i].getDependencies())
          {
            model_dependencies[number / 2] += value;
          }
          success *= (GridKit::Testing::isEqual(model_dependencies, ref[i]));
        }

        return success.report(__func__);
      }

      TestOutcome monitor()
      {
        TestStatus success = true;

        PhasorDynamics::BusInfinite<ScalarT, IdxT> bus(10.0, 20.0);
        auto                                       data = makeData();
        PhasorDynamics::LoadZ<ScalarT, IdxT>       load(data);
        load.getBusPorts().template get<GridKit::PhasorDynamics::LoadZBuses::bus>().connect(&bus);

        LinearAlgebra::Vector<ScalarT, IdxT> h;
        h.resize(load.sizeCurrents());
        bus.bindCurrents(h);
        load.bindCurrents(h, 0);

        bus.allocate();
        load.allocate();

        bus.initialize();
        load.initialize();

        RealT                                     time = 0.0;
        Model::VariableMonitorController<ScalarT> controller(time);
        PhasorDynamics::Component<ScalarT, IdxT>& component = load;
        controller.addMonitor(component.getMonitor());

        std::stringstream os;
        controller.addSink({Model::VariableMonitorFormat::CSV}, os);
        controller.print();

        auto values = Tokenizer<RealT>(os.str(), ',')();
        if (values.size() == 3)
        {
          success *= isEqual(values[1], static_cast<RealT>(-50.0), tol_);
          success *= isEqual(values[2], static_cast<RealT>(-100.0), tol_);
        }
        else
        {
          success = false;
        }

        return success.report(__func__);
      }

#ifdef GRIDKIT_ENABLE_ENZYME
      TestOutcome enzymeJacobian()
      {
        TestStatus success = true;

        RealT R{2.0}; ///< Load resistance
        RealT X{4.0}; ///< Load reactance

        ScalarT Vr{10.0}; ///< Bus real voltage
        ScalarT Vi{20.0}; ///< Bus imaginary voltage

        PhasorDynamics::Bus<ScalarT, IdxT>   bus(Vr, Vi);
        PhasorDynamics::LoadZ<ScalarT, IdxT> load(loadZData(R, X));
        load.getBusPorts().template get<GridKit::PhasorDynamics::LoadZBuses::bus>().connect(&bus);

        LinearAlgebra::Vector<ScalarT, IdxT> h;
        h.resize(load.sizeCurrents());
        bus.bindCurrents(h);
        load.bindCurrents(h, 0);

        bus.allocate();
        load.allocate();

        for (size_t i = 0; i < bus.size(); ++i)
        {
          bus.setVariableIndex(i, i);
          bus.setResidualIndex(i, i);
        }

        bus.initialize();
        load.initialize();

        bus.evaluateResidual();
        load.evaluateResidual();

        bus.evaluateJacobian();
        load.evaluateJacobian();
        load.constructCsr();
        auto* model_jacobian = load.getCsrJacobian();
        auto& output_stream  = Log::misc();
        output_stream << "Sparse Csr Matrix: Load Enzyme Jacobian\n";
        model_jacobian->print(output_stream);

        // Compare model Jacobian with dependencies computed analytically
        std::vector<DependencyTracking::Variable::DependencyMap> ref                = analyticalJacobian(R, X);
        std::vector<DependencyTracking::Variable::DependencyMap> model_dependencies = GridKit::Testing::MapFromCsr(model_jacobian);
        for (size_t i = 0; i < ref.size(); ++i)
        {
          success *= (GridKit::Testing::isEqual(model_dependencies[i], ref[i]));
        }

        return success.report(__func__);
      }
#endif

    private:
      static constexpr RealT tol_ = 10 * std::numeric_limits<ScalarT>::epsilon();

      auto makeData() -> DataT
      {
        using Params   = PhasorDynamics::LoadZParameters;
        using Variable = PhasorDynamics::LoadZMonitorableVariables;

        DataT data;
        data.device_class          = "LoadZ";
        data.disambiguation_string = "loadz_test";

        data.parameters[Params::R] = static_cast<RealT>(2.0);
        data.parameters[Params::X] = static_cast<RealT>(4.0);

        data.monitored_variables.insert(Variable::p);
        data.monitored_variables.insert(Variable::q);

        return data;
      }

      static DataT loadZData(const RealT R, const RealT X)
      {
        using Params = PhasorDynamics::LoadZParameters;

        DataT data;
        data.parameters[Params::R] = R;
        data.parameters[Params::X] = X;
        return data;
      }

      std::vector<DependencyTracking::Variable::DependencyMap> analyticalJacobian(const RealT R,
                                                                                  const RealT X)
      {
        const RealT b = -X / (R * R + X * X);
        const RealT g = R / (R * R + X * X);

        std::vector<DependencyTracking::Variable::DependencyMap> dependencies(2);
        dependencies[0] = {{0, -g}, {1, b}};
        dependencies[1] = {{0, -b}, {1, -g}};

        return dependencies;
      }
    };

  } // namespace Testing
} // namespace GridKit
