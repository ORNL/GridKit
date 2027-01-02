#pragma once

#include <cstddef>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>

#include <GridKit/AutomaticDifferentiation/DependencyTracking/Variable.hpp>
#include <GridKit/Definitions.hpp>
#include <GridKit/Model/PhasorDynamics/Branch/Branch.hpp>
#include <GridKit/Model/PhasorDynamics/Branch/BranchData.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/Bus.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/BusInfinite.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/BusSignalVoltageOut/BusSignalVoltageOut.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Load/LoadZ/LoadZ.hpp>
#include <GridKit/Model/PhasorDynamics/SignalSource/FunctionSignalSource.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModel.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModelData.hpp>
#include <GridKit/Model/Signals/SignalConnector/SignalConnector.hpp>
#include <GridKit/Testing/TestHelpers.hpp>
#include <GridKit/Testing/Testing.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>
#include <GridKit/Utilities/MapFromCsr.hpp>

namespace GridKit
{
  namespace Testing
  {
    using GridKit::PhasorDynamics::BranchBuses;
    using GridKit::PhasorDynamics::BranchParameters;

    using Log = ::GridKit::Utilities::Logger;

    template <class ScalarT, typename IdxT>
    class SystemTests
    {
    private:
      using ComponentT = PhasorDynamics::Component<ScalarT, IdxT>;
      using RealT      = typename ComponentT::RealT;

      static PhasorDynamics::BranchData<RealT, IdxT> branchData(const RealT R,
                                                                const RealT X,
                                                                const RealT G,
                                                                const RealT B,
                                                                const RealT tap   = 1.0,
                                                                const RealT phase = 0.0)
      {
        using Parameter    = PhasorDynamics::BranchParameters;
        using InitialValue = PhasorDynamics::BranchInitialValues;

        PhasorDynamics::BranchData<RealT, IdxT> data;
        data.parameters[Parameter::R] = R;
        data.parameters[Parameter::X] = X;
        data.parameters[Parameter::G] = G;
        data.parameters[Parameter::B] = B;

        data.initial_values[InitialValue::tap]   = tap;
        data.initial_values[InitialValue::phase] = phase;
        return data;
      }

      static PhasorDynamics::LoadZData<RealT, IdxT> loadZData(const RealT R, const RealT X)
      {
        using Params = PhasorDynamics::LoadZParameters;

        PhasorDynamics::LoadZData<RealT, IdxT> data;
        data.parameters[Params::R] = R;
        data.parameters[Params::X] = X;
        return data;
      }

      class InitializationFailureComponent final : public ComponentT
      {
      public:
        InitializationFailureComponent()
        {
          this->size_ = static_cast<IdxT>(1);
        }

        int setGridKitComponentID(IdxT component_id) override final
        {
          this->gridkit_component_id_ = component_id;
          return 0;
        }

        int allocate() override final
        {
          if (!this->allocated_)
          {
            this->allocateVectors(this->size_);
          }

          const auto size = static_cast<std::size_t>(this->size_);
          this->tag_.assign(size, false);
          this->variable_indices_.resize(size);
          this->residual_indices_.resize(size);
          this->allocated_ = true;
          return 0;
        }

        Model::ConfigurationChecks verify() const override final
        {
          return {};
        }

        int initialize() override final
        {
          return 1;
        }

        int tagDifferentiable() override final
        {
          return 0;
        }

        int setAbsoluteTolerance(RealT) override final
        {
          return 0;
        }

        int evaluateResidual() override final
        {
          return 0;
        }

        int evaluateJacobian() override final
        {
          return this->constructCoo();
        }
      };

    public:
      SystemTests()  = default;
      ~SystemTests() = default;

      /// Constructor, allocation, and initialization checks
      TestOutcome constructor()
      {
        TestStatus success = true;

        PhasorDynamics::SystemModel<ScalarT, IdxT>* system = nullptr;

        // Create an empty system
        system = new PhasorDynamics::SystemModel<ScalarT, IdxT>();

        if (system == nullptr)
        {
          std::cout << "Default constructor failed!\n";
          success = false;
          return success.report(__func__);
        }

        delete system;
        system = nullptr;

        PhasorDynamics::SystemModelData<ScalarT, IdxT> data;

        // Set bus data
        data.bus.resize(2);

        // Bus 0
        data.bus[0].bus_id   = 0;
        data.bus[0].bus_type = PhasorDynamics::BusData<ScalarT, IdxT>::BusType::SLACK;

        data.bus[0].initial_values[PhasorDynamics::BusInitialValues::Vr] = 10.0;
        data.bus[0].initial_values[PhasorDynamics::BusInitialValues::Vi] = 20.0;

        // Bus 1
        data.bus[1].bus_id   = 1;
        data.bus[1].bus_type = PhasorDynamics::BusData<ScalarT, IdxT>::BusType::DEFAULT;

        data.bus[1].initial_values[PhasorDynamics::BusInitialValues::Vr] = 30.0;
        data.bus[1].initial_values[PhasorDynamics::BusInitialValues::Vi] = 40.0;

        // Set branch data
        data.branch.resize(1);

        // Branch 0-1
        data.branch[0].buses[BranchBuses::bus1]        = data.bus[0].bus_id;
        data.branch[0].buses[BranchBuses::bus2]        = data.bus[1].bus_id;
        data.branch[0].parameters[BranchParameters::R] = 2.0;
        data.branch[0].parameters[BranchParameters::X] = 4.0;
        data.branch[0].parameters[BranchParameters::G] = 0.2;
        data.branch[0].parameters[BranchParameters::B] = 1.2;

        // Create an empty system model
        system = new PhasorDynamics::SystemModel<ScalarT, IdxT>(data);
        system->allocate();
        system->initialize();
        system->evaluateResidual();

        // Answer keys
        const ScalarT Ir0{17.0};  ///< Solution: real current entering bus-0
        const ScalarT Ii0{-10.0}; ///< Solution: imaginary current entering bus-0
        const ScalarT Ir1{15.0};  ///< Solution: real current entering bus-1
        const ScalarT Ii1{-20.0}; ///< Solution: imaginary current entering bus-1

        auto* bus0 = system->getBus(0);
        auto* bus1 = system->getBus(1);

        success *= isEqual(bus0->Ir(), Ir0);
        success *= isEqual(bus0->Ii(), Ii0);
        success *= isEqual(bus1->Ir(), Ir1);
        success *= isEqual(bus1->Ii(), Ii1);

        delete system;
        system = nullptr;

        return success.report(__func__);
      }

      TestOutcome composer()
      {
        TestStatus success = true;

        RealT R{2.0}; ///< Branch series resistance
        RealT X{4.0}; ///< Branch series reactance
        RealT G{0.2}; ///< Branch shunt conductance
        RealT B{1.2}; ///< Branch shunt charging

        ScalarT Vr1{10.0}; ///< Bus-1 real voltage
        ScalarT Vi1{20.0}; ///< Bus-1 imaginary voltage
        ScalarT Vr2{30.0}; ///< Bus-2 real voltage
        ScalarT Vi2{40.0}; ///< Bus-2 imaginary voltage

        const ScalarT Ir1{17.0};  ///< Solution: real current entering bus-1
        const ScalarT Ii1{-10.0}; ///< Solution: imaginary current entering bus-1
        const ScalarT Ir2{15.0};  ///< Solution: real current entering bus-2
        const ScalarT Ii2{-20.0}; ///< Solution: imaginary current entering bus-2

        // Create an empty system model
        PhasorDynamics::SystemModel<ScalarT, IdxT> system;

        // Add a bus
        PhasorDynamics::BusInfinite<ScalarT, IdxT> bus1(Vr1, Vi1);
        system.addBus(&bus1);

        // Add a bus
        PhasorDynamics::Bus<ScalarT, IdxT> bus2(Vr2, Vi2);
        system.addBus(&bus2);

        PhasorDynamics::Branch<ScalarT, IdxT> branch(branchData(R, X, G, B));
        branch.getBusPorts().template get<GridKit::PhasorDynamics::BranchBuses::bus1>().connect(&bus1);
        branch.getBusPorts().template get<GridKit::PhasorDynamics::BranchBuses::bus2>().connect(&bus2);
        system.addComponent(&branch);

        system.allocate();
        system.initialize();
        system.evaluateResidual();

        success *= isEqual(bus1.Ir(), Ir1);
        success *= isEqual(bus1.Ii(), Ii1);
        success *= isEqual(bus2.Ir(), Ir2);
        success *= isEqual(bus2.Ii(), Ii2);

        return success.report(__func__);
      }

      TestOutcome branchTrips()
      {
        using namespace GridKit::PhasorDynamics;
        TestStatus success = true;

        Bus<ScalarT, IdxT>                 a(1.0, 1.0), b(3.0, 0.0);
        BusSignalVoltageOut<ScalarT, IdxT> commands(0.25, 0.5);
        a.setBusID(1);
        b.setBusID(2);
        commands.setBusID(3);

        Signals::SignalConnector<ScalarT, IdxT> zero, s1, s2;
        FunctionSignalSource<ScalarT, IdxT>     source;
        source.getPorts().out[FunctionSignalSourceSignalOutputs::sr].connect(&zero);
        commands.getPorts().in[BusSignalInputs::ir].connect(&zero);
        commands.getPorts().in[BusSignalInputs::ii].connect(&zero);

        auto data                                       = branchData(1.0, 0.0, 2.0, 0.0);
        data.initial_values[BranchInitialValues::trip1] = 1.0;
        Branch<ScalarT, IdxT> line(data);
        line.getBusPorts()[BranchBuses::bus1].connect(&a);
        line.getBusPorts()[BranchBuses::bus2].connect(&b);

        SystemModel<ScalarT, IdxT> sys;
        sys.addBus(&a);
        sys.addBus(&b);
        sys.addBus(&commands);
        sys.addComponent(&line);
        sys.addComponent(&source);
        success *= sys.allocate() == 0;
        success *= sys.initialize() == 0;

        auto check = [&](double t1, double t2, double ar, double ai, double br, double bi)
        {
          commands.Vr() = t1;
          commands.Vi() = t2;
          sys.evaluateResidual();
          success *= isEqual(a.Ir(), ar) && isEqual(a.Ii(), ai);
          success *= isEqual(b.Ir(), br) && isEqual(b.Ii(), bi);
        };

        // Y11 = Y22 = -2, Y12 = Y21 = 1. Each open-end admittance is -1.5.
        // With no signal connected, the initial trip keeps terminal 1 open.
        check(0, 0, 0, 0, -4.5, 0);
#ifdef GRIDKIT_ENABLE_ENZYME
        success *= isEqual(MapFromCsr(sys.getCsrJacobian())[2].at(2), -1.5);
#endif

        commands.getPorts().out[BusSignalOutputs::vr].connect(&s1);
        commands.getPorts().out[BusSignalOutputs::vi].connect(&s2);
        line.getPorts().in[BranchSignalInputs::trip1].connect(&s1);
        line.getPorts().in[BranchSignalInputs::trip2].connect(&s2);
        success *= !line.verify().passed();
        success *= sys.allocate() == 0;
        success *= sys.initialize() == 0;

        check(0, 0, 1, -2, -5, 1);
        check(1, 0, 0, 0, -4.5, 0);
        check(0, 1, -1.5, -1.5, 0, 0);
        check(1, 1, 0, 0, 0, 0);
        check(0.25, 0.5, -0.1875, -1.3125, -2.4375, 0.375);
#ifdef GRIDKIT_ENABLE_ENZYME
        sys.evaluateJacobian();
        const auto rows  = MapFromCsr(sys.getCsrJacobian());
        success         *= line.nnz() == 24;
        success         *= isEqual(rows[0].at(4), 0.25);
        success         *= isEqual(rows[0].at(5), -1.875);
        success         *= isEqual(rows[2].at(4), 0.25);
        success         *= isEqual(rows[2].at(5), 4.875);

        line.getPorts().in[BranchSignalInputs::trip1].connect(&zero);
        success             *= sys.allocate() == 0;
        success             *= line.nnz() == 20;
        const auto one_trip  = MapFromCsr(sys.getCsrJacobian());
        success             *= !one_trip[0].contains(4);
        success             *= isEqual(one_trip[0].at(5), -2.5);

        // A time-only trip still changes the voltage derivatives.
        Signals::SignalConnector<ScalarT, IdxT> ramp;
        source.setFunction(FunctionSignalSourceSignalOutputs::si, [](RealT t)
                           { return t; });
        source.getPorts().out[FunctionSignalSourceSignalOutputs::si].connect(&ramp);
        line.getPorts().in[BranchSignalInputs::trip2].connect(&ramp);
        success *= sys.allocate() == 0;
        success *= line.nnz() == 16;
        for (RealT t : {1.0, 0.25})
        {
          sys.updateTime(t, 0.0);
          sys.evaluateJacobian();
          const auto jac  = MapFromCsr(sys.getCsrJacobian());
          success        *= isEqual(jac[0].at(0), -2.0 + 0.5 * t);
          success        *= isEqual(jac[2].at(2), -2.0 * (1.0 - t));
        }

        line.getPorts().in[BranchSignalInputs::trip1].connect(&s1);
        line.getPorts().in[BranchSignalInputs::trip2].connect(&s2);
        success *= sys.allocate() == 0;
        success *= line.nnz() == 24;
        success *= isEqual(MapFromCsr(sys.getCsrJacobian())[0].at(5), -1.875);
#endif

        return success.report(__func__);
      }

      /// Reconnecting an input can change columns without resizing the system.
      TestOutcome reconnectSignal()
      {
        using namespace GridKit::PhasorDynamics;
        using Output = FunctionSignalSourceSignalOutputs;

        TestStatus success = true;

        Signals::SignalConnector<ScalarT, IdxT> vr, vi, zero, si;
        FunctionSignalSource<ScalarT, IdxT>     source;
        BusSignalVoltageOut<ScalarT, IdxT>      output(0.75, 0.25);
        Bus<ScalarT, IdxT>                      bus(1.0, 0.0);
        source.setFunction(Output::si, [](RealT t)
                           { return 1.0 - t; });
        source.getPorts().out[Output::sr].connect(&zero);
        source.getPorts().out[Output::si].connect(&si);
        output.getPorts().in[BusSignalInputs::ir].connect(&zero);
        output.getPorts().in[BusSignalInputs::ii].connect(&zero);
        output.getPorts().out[BusSignalOutputs::vr].connect(&vr);
        output.getPorts().out[BusSignalOutputs::vi].connect(&vi);
        output.setBusID(1);
        bus.setFaultImpedance(1.0, 1.0);

        SystemModel<ScalarT, IdxT> system;
        system.addBus(&bus);
        system.addBus(&output);
        system.addComponent(&source);
        for (auto* signal : {&vr, &vi, &si})
        {
          bus.getPorts().in[BusSignalInputs::fault].connect(signal);
          success *= system.allocate() == 0;
          success *= isEqual(si.read(), 1.0);

#ifdef GRIDKIT_ENABLE_ENZYME
          // I = -u V / (1 + j). Only a solver variable adds a column for u.
          using DependencyMap = DependencyTracking::Variable::DependencyMap;
          const auto    rows  = MapFromCsr(system.getCsrJacobian());
          const auto    u     = signal->read();
          DependencyMap ir{{0, -0.5 * u}, {1, -0.5 * u}};
          DependencyMap ii{{0, 0.5 * u}, {1, -0.5 * u}};
          if (signal != &si)
          {
            ir[signal->getVariableIndex()] = -0.5;
            ii[signal->getVariableIndex()] = 0.5;
          }
          success *= isEqual(rows[0], ir);
          success *= isEqual(rows[1], ii);
#endif
        }

        // The solver can retry an earlier time.
        for (const RealT t : {0.5, 0.25})
        {
          system.updateTime(t, 0.0);
          success *= isEqual(si.read(), 1.0 - t);
        }
        return success.report(__func__);
      }

#ifdef GRIDKIT_ENABLE_ENZYME
      TestOutcome isolatedBusJacobian()
      {
        TestStatus success = true;

        PhasorDynamics::BusInfinite<ScalarT, IdxT> source(1.0, 0.0);
        PhasorDynamics::Bus<ScalarT, IdxT>         bus(1.0, 0.0);
        PhasorDynamics::Branch<ScalarT, IdxT>      branch(branchData(0.1, 0.2, 0.0, 0.0));
        branch.getBusPorts().template get<GridKit::PhasorDynamics::BranchBuses::bus1>().connect(&source);
        branch.getBusPorts().template get<GridKit::PhasorDynamics::BranchBuses::bus2>().connect(&bus);
        PhasorDynamics::SystemModel<ScalarT, IdxT> system;
        system.addBus(&source);
        system.addBus(&bus);
        system.addComponent(&branch);
        success *= system.allocate() == 0;
        success *= system.initialize() == 0;
        success *= system.evaluateJacobian() == 0;

        const IdxT nnz  = system.getCsrJacobian()->getNnz();
        success        *= system.size() == 2;
        success        *= branch.nnz() == 4;
        success        *= isEqual(MapFromCsr(system.getCsrJacobian())[0].at(0), -2.0);

        branch.setG(1.0);
        success *= system.evaluateJacobian() == 0;
        success *= isEqual(MapFromCsr(system.getCsrJacobian())[0].at(0), -2.5);

        success *= branch.setInService(false) == 0;
        success *= system.evaluateResidual() == 0;
        success *= system.evaluateJacobian() == 0;
        success *= isEqual(bus.Ir(), ScalarT{0.0});
        success *= isEqual(bus.Ii(), ScalarT{0.0});

        // Both voltage variables remain, but their KCL rows are identically zero.
        auto* jacobian  = system.getCsrJacobian();
        success        *= jacobian->getNnz() == nnz;
        for (IdxT i = 0; i < nnz; ++i)
        {
          success *= isEqual(jacobian->getValues()[i], RealT{0.0});
        }

        return success.report(__func__);
      }
#endif

      TestOutcome reallocateAfterTopologyChange()
      {
        TestStatus success = true;

        PhasorDynamics::SystemModel<ScalarT, IdxT> system;
        PhasorDynamics::Bus<ScalarT, IdxT>         bus1(1.0, 0.0);
        PhasorDynamics::Bus<ScalarT, IdxT>         bus2(1.0, 0.0);
        PhasorDynamics::LoadZ<ScalarT, IdxT>       load(PhasorDynamics::LoadZData<RealT, IdxT>{});
        load.getBusPorts().template get<GridKit::PhasorDynamics::LoadZBuses::bus>().connect(&bus1);

        system.addBus(&bus1);
        system.addComponent(&load);
        success                    *= system.allocate() == 0;
        const IdxT size_before_bus  = system.size();

        system.addBus(&bus2);
        success *= system.allocate() == 0;
        success *= system.size() == size_before_bus + bus2.size();

#ifdef GRIDKIT_ENABLE_ENZYME
        const auto* jacobian  = system.getCsrJacobian();
        success              *= jacobian != nullptr;

        IdxT nnz_without_branch = 0;
        if (jacobian != nullptr)
        {
          success            *= jacobian->getNumRows() == system.size();
          success            *= jacobian->getNumColumns() == system.size();
          nnz_without_branch  = jacobian->getNnz();
        }
#endif

        PhasorDynamics::Branch<ScalarT, IdxT> branch(PhasorDynamics::BranchData<RealT, IdxT>{});
        branch.getBusPorts().template get<GridKit::PhasorDynamics::BranchBuses::bus1>().connect(&bus1);
        branch.getBusPorts().template get<GridKit::PhasorDynamics::BranchBuses::bus2>().connect(&bus2);
        system.addComponent(&branch);
        success *= system.allocate() == 0;
        success *= system.evaluateJacobian() == 0;

#ifdef GRIDKIT_ENABLE_ENZYME
        jacobian  = system.getCsrJacobian();
        success  *= jacobian != nullptr;
        if (jacobian != nullptr)
        {
          success *= jacobian->getNumRows() == system.size();
          success *= jacobian->getNumColumns() == system.size();
          success *= jacobian->getNnz() > nnz_without_branch;
        }
#endif

        return success.report(__func__);
      }

      TestOutcome modelVectorsAliasSystemStorage()
      {
        TestStatus success = true;

        PhasorDynamics::SystemModel<ScalarT, IdxT> system;
        PhasorDynamics::Bus<ScalarT, IdxT>         bus1(1.0, 2.0);
        PhasorDynamics::BusInfinite<ScalarT, IdxT> infinite_bus;
        PhasorDynamics::Bus<ScalarT, IdxT>         bus2(3.0, 4.0);
        PhasorDynamics::Branch<ScalarT, IdxT>      branch(PhasorDynamics::BranchData<RealT, IdxT>{});
        branch.getBusPorts().template get<GridKit::PhasorDynamics::BranchBuses::bus1>().connect(&bus1);
        branch.getBusPorts().template get<GridKit::PhasorDynamics::BranchBuses::bus2>().connect(&bus2);
        PhasorDynamics::LoadZ<ScalarT, IdxT> load(loadZData(1.0, 1.0));
        load.getBusPorts().template get<GridKit::PhasorDynamics::LoadZBuses::bus>().connect(&bus2);

        system.addBus(&bus1);
        system.addBus(&infinite_bus);
        system.addBus(&bus2);
        system.addComponent(&branch);
        system.addComponent(&load);

        if (system.allocate() != 0
            || system.setAbsoluteTolerance(1e-4) != 0)
        {
          success = false;
          return success.report(__func__);
        }

        auto checkAlias = [&](auto& system_vector, auto& model_vector, IdxT offset)
        {
          auto*      system_data = system_vector.getData();
          auto*      model_data  = model_vector.getData();
          const auto first       = static_cast<std::size_t>(offset);

          if (!system_data || model_data != system_data + first)
          {
            success = false;
            return;
          }

          success *= system_vector.setToConst(ScalarT{3.0}) == 0;
          success *= isEqual(model_data[0], ScalarT{3.0});

          success *= model_vector.setToConst(ScalarT{4.0}) == 0;
          success *= isEqual(system_data[first], ScalarT{4.0});
        };

        auto checkModel = [&](auto& model, IdxT offset)
        {
          success *= model.getVariableIndex(0) == offset;
          success *= model.getResidualIndex(0) == offset;

          checkAlias(system.y(), model.y(), offset);
          checkAlias(system.yp(), model.yp(), offset);
          checkAlias(system.getResidual(), model.getResidual(), offset);
          checkAlias(system.absoluteTolerance(), model.absoluteTolerance(), offset);
        };

        const IdxT bus2_offset = bus1.size();
        const IdxT load_offset = bus1.size() + bus2.size();
        const auto bus2_first  = static_cast<std::size_t>(bus2_offset);

        auto rebind = [&](auto& model, IdxT offset)
        {
          return model.bind(system.y(),
                            system.yp(),
                            system.getResidual(),
                            system.absoluteTolerance(),
                            offset);
        };

        // Rebinding the same slices is a no-op.
        success *= rebind(bus2, bus2_offset) == 0;
        success *= rebind(load, load_offset) == 0;

        checkModel(bus2, bus2_offset);
        checkModel(load, load_offset);

        // Tags remain model-owned and are collected separately.
        system.tag()[bus2_first]  = true;
        success                  *= system.tagDifferentiable() == 0;
        success                  *= !system.tag()[bus2_first];

        bus2.tag()[0]  = true;
        success       *= !system.tag()[bus2_first];

        return success.report(__func__);
      }

      /**
       * @brief Test for exception when signals are incorrectly configured
       */
      TestOutcome signalError()
      {
        using namespace GridKit::PhasorDynamics;
        auto data = parseSystemModelData("ThreeBusBasicBad.json");
        auto sys  = SystemModel<double, size_t>(data);

        TestStatus status{true};
        const auto previous_verbosity = Log::verbosity();
        // Suppress the expected signal-configuration error below.
        // Use EVERYTHING to inspect the diagnostic.
        Log::setVerbosity(Log::Verbosity::NONE);
        status *= throws<std::runtime_error>(
            [&]()
            { sys.allocate(); });
        Log::setVerbosity(previous_verbosity);

        // A bus input must have a linked source.
        SystemModelData<RealT, IdxT> unlinked;
        unlinked.signal.push_back({"fault", 1});
        auto& bus_data    = unlinked.bus.emplace_back();
        bus_data.bus_type = BusData<RealT, IdxT>::BusType::DEFAULT;

        bus_data.signal_inputs[BusSignalInputs::fault] = 1;
        SystemModel<ScalarT, IdxT> system(unlinked);

        auto& bus  = dynamic_cast<Bus<ScalarT, IdxT>&>(*system.getBus(bus_data.bus_id));
        status    *= bus.setFaultImpedance(1.0, 1.0) == 0;
        status    *= !system.verify().passed();

        return status.report(__func__);
      }

      /**
       * @brief Test for exception when a child cannot bind to system storage
       */
      TestOutcome allocationError()
      {
        using namespace GridKit::PhasorDynamics;

        TestStatus                 status{true};
        SystemModel<ScalarT, IdxT> system;
        Bus<ScalarT, IdxT>         bus(ScalarT{1.0}, ScalarT{0.0});

        status *= bus.allocate() == 0;
        system.addBus(&bus);
        const auto previous_verbosity = Log::verbosity();
        // Suppress the expected child-allocation error below.
        // Use EVERYTHING to inspect the diagnostic.
        Log::setVerbosity(Log::Verbosity::NONE);
        status *= throws<std::runtime_error>(
            [&]()
            { system.allocate(); });
        Log::setVerbosity(previous_verbosity);

        return status.report(__func__);
      }

      /// SystemModel propagates a statically valid component's initialization error.
      TestOutcome componentInitializationError()
      {
        TestStatus success = true;

        PhasorDynamics::SystemModel<ScalarT, IdxT> system;
        InitializationFailureComponent             component;
        system.addComponent(&component);

        success *= system.verify().passed();

        const auto previous_verbosity = Log::verbosity();
        Log::setVerbosity(Log::Verbosity::NONE);

        if (system.hasJacobian())
        {
          success *= throws<std::runtime_error>([&]()
                                                { system.allocate(); });
        }
        else
        {
          success *= system.allocate() == 0;
          success *= system.initialize() != 0;
        }

        Log::setVerbosity(previous_verbosity);
        return success.report(__func__);
      }

#ifdef GRIDKIT_ENABLE_ENZYME
      TestOutcome jacobian()
      {
        TestStatus success = true;

        PhasorDynamics::SystemModelData<ScalarT, IdxT> data;

        // Set bus data
        data.bus.resize(2);

        // Bus 0
        data.bus[0].bus_id   = 0;
        data.bus[0].bus_type = PhasorDynamics::BusData<ScalarT, IdxT>::BusType::SLACK;

        data.bus[0].initial_values[PhasorDynamics::BusInitialValues::Vr] = 10.0;
        data.bus[0].initial_values[PhasorDynamics::BusInitialValues::Vi] = 20.0;

        // Bus 1
        data.bus[1].bus_id   = 1;
        data.bus[1].bus_type = PhasorDynamics::BusData<ScalarT, IdxT>::BusType::DEFAULT;

        data.bus[1].initial_values[PhasorDynamics::BusInitialValues::Vr] = 30.0;
        data.bus[1].initial_values[PhasorDynamics::BusInitialValues::Vi] = 40.0;

        // Set branch data
        data.branch.resize(1);

        // Branch 0-1
        data.branch[0].buses[BranchBuses::bus1]        = data.bus[0].bus_id;
        data.branch[0].buses[BranchBuses::bus2]        = data.bus[1].bus_id;
        data.branch[0].parameters[BranchParameters::R] = 2.0;
        data.branch[0].parameters[BranchParameters::X] = 4.0;
        data.branch[0].parameters[BranchParameters::G] = 0.2;
        data.branch[0].parameters[BranchParameters::B] = 1.2;

        // Jacobian via DependencyTracking
        std::vector<DependencyTracking::Variable::DependencyMap> dependency_tracking_jacobian = DependencyTrackingJacobian(data);

        // Jacobian via Enzyme
        std::vector<DependencyTracking::Variable::DependencyMap> enzyme_jacobian = EnzymeJacobian(data);

        /// Compare DependencyTracking dependencies to Enzyme's
        for (size_t i = 0; i < dependency_tracking_jacobian.size(); ++i)
        {
          success *= (GridKit::Testing::isEqual(dependency_tracking_jacobian[i], enzyme_jacobian[i]));
        }

        return success.report(__func__);
      }

    private:
      std::vector<DependencyTracking::Variable::DependencyMap> DependencyTrackingJacobian(
          PhasorDynamics::SystemModelData<ScalarT, IdxT> data)
      {
        // Create an empty system model
        PhasorDynamics::SystemModel<DependencyTracking::Variable, IdxT> system(data);

        // Allocate and initialize the system
        system.allocate();
        system.initialize();

        // Evaluate and get the system Jacobian
        system.evaluateResidual();
        system.evaluateJacobian();
        auto* system_jacobian = system.getCsrJacobian();
        auto& output_stream   = Log::misc();
        output_stream << "Sparse Csr Matrix: System Jacobian with DependencyTracking\n";
        system_jacobian->print(output_stream);

        return GridKit::Testing::MapFromCsr(system_jacobian);
      }

      std::vector<DependencyTracking::Variable::DependencyMap> EnzymeJacobian(
          PhasorDynamics::SystemModelData<ScalarT, IdxT> data)
      {
        // Create an empty system model
        PhasorDynamics::SystemModel<ScalarT, IdxT> system(data);

        // Allocate and initialize the system
        system.allocate();
        system.initialize();

        // Evaluate and get the system Jacobian
        system.evaluateResidual();
        system.evaluateJacobian();
        auto* system_jacobian = system.getCsrJacobian();
        auto& output_stream   = Log::misc();
        output_stream << "Sparse Csr Matrix: System Jacobian with Enzyme\n";
        system_jacobian->print(output_stream);

        return GridKit::Testing::MapFromCsr(system_jacobian);
      }
#endif
    };
  } // namespace Testing
} // namespace GridKit
