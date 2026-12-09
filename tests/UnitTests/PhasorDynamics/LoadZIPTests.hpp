#pragma once

#include <iostream>
#include <sstream>

#include <GridKit/AutomaticDifferentiation/DependencyTracking/Variable.hpp>
#include <GridKit/Definitions.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/Bus.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/BusInfinite.hpp>
#include <GridKit/Model/PhasorDynamics/Load/LoadZIP/LoadZIP.hpp>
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
    class LoadZIPTests
    {
    public:
      using RealT = typename PhasorDynamics::Component<ScalarT, IdxT>::RealT;
      using DataT = PhasorDynamics::LoadZIPData<RealT, IdxT>;

      LoadZIPTests()  = default;
      ~LoadZIPTests() = default;

      TestOutcome constructor()
      {
        TestStatus success = true;

        auto* bus = new PhasorDynamics::Bus<ScalarT, IdxT>(1.0, 0.0);

        auto* load = new PhasorDynamics::LoadZIP<ScalarT, IdxT>(DataT{});
        load->getBusPorts().template get<GridKit::PhasorDynamics::LoadZIPBuses::bus>().connect(bus);

        success *= (load != nullptr);

        if (load)
        {
          delete load;
        }

        auto                                   data = makeData();
        PhasorDynamics::LoadZIP<ScalarT, IdxT> monitored_load(data);
        monitored_load.getBusPorts().template get<GridKit::PhasorDynamics::LoadZIPBuses::bus>().connect(bus);
        PhasorDynamics::Component<ScalarT, IdxT>& monitored_component  = monitored_load;
        success                                                       *= (monitored_component.getMonitor() != nullptr);

        delete bus;

        return success.report(__func__);
      }

      TestOutcome initialization()
      {
        TestStatus success = true;

        PhasorDynamics::BusInfinite<ScalarT, IdxT> bus(0.3, 0.4);
        PhasorDynamics::LoadZIP<ScalarT, IdxT>     load(loadZIPData(-3.2, -2.6, 0.2, 0.4));
        load.getBusPorts().template get<GridKit::PhasorDynamics::LoadZIPBuses::bus>().connect(&bus);

        LinearAlgebra::Vector<ScalarT, IdxT> h;
        h.resize(load.sizeCurrents());
        bus.bindCurrents(h);
        load.bindCurrents(h, 0);

        bus.allocate();
        load.allocate();

        bus.initialize();
        load.initialize();

        const auto* y   = load.y().getData();
        const auto* yp  = load.yp().getData();
        success        *= isEqual(y[0], static_cast<ScalarT>(-3.2), tol_);
        success        *= isEqual(y[1], static_cast<ScalarT>(-2.6), tol_);
        success        *= isEqual(yp[0], static_cast<ScalarT>(0.0), tol_);
        success        *= isEqual(yp[1], static_cast<ScalarT>(0.0), tol_);

        return success.report(__func__);
      }

      /// The ZIP anchor is the bus voltage sampled at initialization, so the
      /// load draws exactly the state current at every initialized voltage.
      TestOutcome dispatchAtInitializedVoltage()
      {
        TestStatus success = true;

        const RealT ir{-3.2};
        const RealT ii{-2.6};

        PhasorDynamics::BusInfinite<ScalarT, IdxT> bus(1.2, 0.9);
        PhasorDynamics::LoadZIP<ScalarT, IdxT>     load(loadZIPData(ir, ii, 0.2, 0.4));
        load.getBusPorts().template get<GridKit::PhasorDynamics::LoadZIPBuses::bus>().connect(&bus);

        LinearAlgebra::Vector<ScalarT, IdxT> h;
        h.resize(load.sizeCurrents());
        bus.bindCurrents(h);
        load.bindCurrents(h, 0);

        bus.allocate();
        load.allocate();

        bus.initialize();
        success *= load.initialize() == 0;
        bus.evaluateResidual();
        load.evaluateResidual();

        const auto* y  = load.y().getData();
        const auto* f  = load.getResidual().getData();
        success       *= isEqual(y[0], static_cast<ScalarT>(ir), tol_);
        success       *= isEqual(y[1], static_cast<ScalarT>(ii), tol_);
        success       *= isEqual(f[0], static_cast<ScalarT>(0.0), tol_);
        success       *= isEqual(f[1], static_cast<ScalarT>(0.0), tol_);

        // Reinitializing at a different voltage anchors the same current
        // there.
        bus.Vr() = 0.6;
        bus.Vi() = 0.8;
        bus.y().setDataUpdated();
        success *= load.initialize() == 0;
        bus.evaluateResidual();
        load.evaluateResidual();

        success *= isEqual(y[0], static_cast<ScalarT>(ir), tol_);
        success *= isEqual(y[1], static_cast<ScalarT>(ii), tol_);
        success *= isEqual(f[0], static_cast<ScalarT>(0.0), tol_);
        success *= isEqual(f[1], static_cast<ScalarT>(0.0), tol_);

        // A zero initialization voltage has no anchor and must fail.
        bus.Vr() = 0.0;
        bus.Vi() = 0.0;
        bus.y().setDataUpdated();
        success *= load.initialize() != 0;

        return success.report(__func__);
      }

      TestOutcome residual()
      {
        TestStatus success = true;

        PhasorDynamics::BusInfinite<ScalarT, IdxT> bus(0.3, 0.4);
        PhasorDynamics::LoadZIP<ScalarT, IdxT>     load(loadZIPData(-3.2, -2.6, 0.2, 0.4));
        load.getBusPorts().template get<GridKit::PhasorDynamics::LoadZIPBuses::bus>().connect(&bus);

        LinearAlgebra::Vector<ScalarT, IdxT> h;
        h.resize(load.sizeCurrents());
        bus.bindCurrents(h);
        load.bindCurrents(h, 0);

        bus.allocate();
        load.allocate();

        bus.initialize();
        load.initialize();

        bus.Vr() = 0.9;
        bus.Vi() = 1.2;
        bus.y().setDataUpdated();

        load.evaluateResidual();
        bus.evaluateResidual();

        const auto* f  = load.getResidual().getData();
        success       *= isEqual(f[0], static_cast<ScalarT>(128.0 / 75.0), tol_);
        success       *= isEqual(f[1], static_cast<ScalarT>(104.0 / 75.0), tol_);
        success       *= isEqual(bus.Ir(), static_cast<ScalarT>(-3.2), tol_);
        success       *= isEqual(bus.Ii(), static_cast<ScalarT>(-2.6), tol_);

        return success.report(__func__);
      }

      TestOutcome monitor()
      {
        TestStatus success = true;

        PhasorDynamics::BusInfinite<ScalarT, IdxT> bus(0.3, 0.4);
        auto                                       data = makeData();
        PhasorDynamics::LoadZIP<ScalarT, IdxT>     load(data);
        load.getBusPorts().template get<GridKit::PhasorDynamics::LoadZIPBuses::bus>().connect(&bus);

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
        if (values.size() == 6)
        {
          success *= isEqual(values[1], -3.2, tol_);
          success *= isEqual(values[2], -2.6, tol_);
          success *= isEqual(values[3], std::sqrt(17.0), tol_);
          success *= isEqual(values[4], -2.0, tol_);
          success *= isEqual(values[5], -0.5, tol_);
        }
        else
        {
          success = false;
        }

        return success.report(__func__);
      }

#ifdef GRIDKIT_ENABLE_ENZYME
      TestOutcome jacobian()
      {
        TestStatus success = true;

        const RealT ir{-3.2};
        const RealT ii{-2.6};
        const RealT alphaI{4.0};
        const RealT alphaP{2.0};

        auto dependency_tracking_jacobian = DependencyTrackingJacobian(ir, ii, alphaI, alphaP);
        auto enzyme_jacobian              = EnzymeJacobian(ir, ii, alphaI, alphaP);

        for (size_t i = 0; i < dependency_tracking_jacobian.size(); ++i)
        {
          success *= GridKit::Testing::isEqual(dependency_tracking_jacobian[i], enzyme_jacobian[i]);
        }

        return success.report(__func__);
      }

    private:
      std::vector<DependencyTracking::Variable::DependencyMap> DependencyTrackingJacobian(
          const RealT ir, const RealT ii, const RealT alphaI, const RealT alphaP)
      {
        DependencyTracking::Variable Vr{0.3};
        DependencyTracking::Variable Vi{0.4};

        PhasorDynamics::Bus<DependencyTracking::Variable, IdxT>     bus(Vr, Vi);
        PhasorDynamics::LoadZIP<DependencyTracking::Variable, IdxT> load(loadZIPData(ir, ii, alphaI, alphaP));
        load.getBusPorts().template get<GridKit::PhasorDynamics::LoadZIPBuses::bus>().connect(&bus);

        LinearAlgebra::Vector<DependencyTracking::Variable, IdxT> h;
        h.resize(load.sizeCurrents());
        bus.bindCurrents(h);
        load.bindCurrents(h, 0);

        bus.allocate();
        load.allocate();

        for (size_t i = 0; i < bus.size(); ++i)
        {
          bus.setVariableIndex(i, i + load.size()); // Reset bus variable indices
          bus.setResidualIndex(i, i + load.size()); // Reset bus residual indices
        }

        bus.initialize();
        load.initialize();

        load.updateTime(0.0, 1.0);

        bus.evaluateResidual();
        load.evaluateResidual(); //< Tracks dependencies
        load.evaluateJacobian(); //< Converts dependencies to CSR
        auto* model_jacobian = load.getCsrJacobian();
        auto& output_stream  = Log::misc();
        output_stream << "Sparse Csr Matrix: LoadZIP DependencyTracking Jacobian\n";
        model_jacobian->print(output_stream);

        return GridKit::Testing::MapFromCsr(model_jacobian);
      }

      std::vector<DependencyTracking::Variable::DependencyMap> EnzymeJacobian(
          const RealT ir, const RealT ii, const RealT alphaI, const RealT alphaP)
      {
        ScalarT Vr{0.3};
        ScalarT Vi{0.4};

        PhasorDynamics::Bus<ScalarT, IdxT>     bus(Vr, Vi);
        PhasorDynamics::LoadZIP<ScalarT, IdxT> load(loadZIPData(ir, ii, alphaI, alphaP));
        load.getBusPorts().template get<GridKit::PhasorDynamics::LoadZIPBuses::bus>().connect(&bus);

        LinearAlgebra::Vector<ScalarT, IdxT> h;
        h.resize(load.sizeCurrents());
        bus.bindCurrents(h);
        load.bindCurrents(h, 0);

        bus.allocate();
        load.allocate();

        for (size_t i = 0; i < bus.size(); ++i)
        {
          bus.setVariableIndex(i, i + load.size()); // Reset bus variable indices
          bus.setResidualIndex(i, i + load.size()); // Reset bus residual indices
        }

        bus.initialize();
        load.initialize();

        load.updateTime(0.0, 1.0);

        bus.evaluateResidual();
        load.evaluateResidual();

        bus.evaluateJacobian();
        load.evaluateJacobian();
        load.constructCsr();
        auto* model_jacobian = load.getCsrJacobian();
        auto& output_stream  = Log::misc();
        output_stream << "Sparse Csr Matrix: LoadZIP Enzyme Jacobian\n";
        model_jacobian->print(output_stream);

        return GridKit::Testing::MapFromCsr(model_jacobian);
      }
#endif

    private:
      static constexpr RealT tol_ = 10 * std::numeric_limits<ScalarT>::epsilon();

      auto makeData() -> DataT
      {
        using Params       = PhasorDynamics::LoadZIPParameters;
        using InitialValue = PhasorDynamics::LoadZIPInitialValues;
        using Variable     = PhasorDynamics::LoadZIPMonitorableVariables;

        DataT data;
        data.device_class          = "LoadZIP";
        data.disambiguation_string = "loadzip_test";

        data.parameters[Params::alphaI] = static_cast<RealT>(0.2);
        data.parameters[Params::alphaP] = static_cast<RealT>(0.4);

        data.initial_values[InitialValue::ir] = static_cast<RealT>(-3.2);
        data.initial_values[InitialValue::ii] = static_cast<RealT>(-2.6);

        data.monitored_variables.insert(Variable::ir);
        data.monitored_variables.insert(Variable::ii);
        data.monitored_variables.insert(Variable::im);
        data.monitored_variables.insert(Variable::p);
        data.monitored_variables.insert(Variable::q);

        return data;
      }

      static DataT loadZIPData(const RealT ir, const RealT ii, const RealT alphaI, const RealT alphaP)
      {
        using Params       = PhasorDynamics::LoadZIPParameters;
        using InitialValue = PhasorDynamics::LoadZIPInitialValues;

        DataT data;
        data.parameters[Params::alphaI] = alphaI;
        data.parameters[Params::alphaP] = alphaP;

        data.initial_values[InitialValue::ir] = ir;
        data.initial_values[InitialValue::ii] = ii;
        return data;
      }
    }; // class LoadZIPTests

  } // namespace Testing
} // namespace GridKit
