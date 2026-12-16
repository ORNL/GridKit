#pragma once

#include <cmath>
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
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Load/LoadZ/LoadZ.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModel.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModelData.hpp>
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

      static PhasorDynamics::SystemModelData<RealT, IdxT> relayNetwork()
      {
        using namespace PhasorDynamics;
        std::istringstream stream{R"({
          "header":{"case_name":"Relays","case_description":"","case_comments":""},
          "params":{"freq_base":60,"va_base":100000000},
          "buses":[{"number":1,"name":"A","class":"Bus","params":{}},
                   {"number":2,"name":"B","class":"Bus","params":{}}],
          "signals":[{"name":"trip1","signal_id":1},{"name":"trip2","signal_id":2},
                     {"name":"ir1","signal_id":3},{"name":"ii1","signal_id":4},
                     {"name":"ir2","signal_id":5},{"name":"ii2","signal_id":6}],
          "devices":[
            {"class":"Branch","id":"Line.A","params":{"X":0.1},
             "ports":{"bus1":1,"bus2":2,"trip1":1,"trip2":2,"ir1":3,"ii1":4,"ir2":5,"ii2":6}},
            {"class":"InverseTimeRelay","id":"A",
             "ports":{"input_real":3,"input_imag":4,"trip":1},
             "params":{"pickup":1,"TD":1,"A":0.14,"B":0.1,"alpha":0.02,"tr":1,"Ts":0.01}},
            {"class":"InverseTimeRelay","id":"B",
             "ports":{"input_real":5,"input_imag":6,"trip":2},
             "params":{"pickup":1,"TD":1,"A":0.14,"B":0.1,"alpha":0.02,"tr":1,"Ts":0.01}}
          ]})"};

        auto data                                        = parseSystemModelData(stream);
        data.bus[1].initial_values[BusInitialValues::Vr] = 0.6;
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
        success        *= nnz > 0;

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

      TestOutcome branchRelays()
      {
        using namespace PhasorDynamics;
        TestStatus                 success = true;
        auto                       data    = relayNetwork();
        SystemModel<ScalarT, IdxT> system(data);
        system.allocate();
        system.initialize();
        auto* a = system.getComponent("InverseTimeRelay_A");
        auto* b = system.getComponent("InverseTimeRelay_B");

        const auto K            = std::pow(4.0, 0.02) - 1.0;
        const auto operate_time = (0.14 + 0.1 * Math::ramp(K)) / K;

        success *= system.size() == 8 && system.getBranch("Line.A")->size() == 0;
        success *= isEqual(a->yp().getData()[0], 1.0 / operate_time, 1e-12);

        // A signal read must reflect the current iterate before a residual evaluation.
        auto* ii1            = system.getSignalNode(4);
        success             *= isEqual(ii1->read(), 4.0, 1e-12);
        b->y().getData()[1]  = 1.0;
        success             *= isEqual(ii1->read(), 0.0);
        system.evaluateResidual();
        success *= isEqual(system.getBus(1)->Ii(), 0.0);
        success *= isEqual(system.getBus(2)->Ii(), 0.0);
        success *= isEqual(b->getResidual().getData()[1], 0.0);

        // Relay A must see B's cleared trip when computing its initial rate.
        system.initialize();
        system.evaluateResidual();
        success *= isEqual(a->getResidual().getData()[0], 0.0, 1e-12);
        success *= isEqual(system.getBus(1)->Ii(), 4.0, 1e-12);

        // A 2:1 tap gives terminal magnitudes 0.5 and 1.0.
        system.getBranch("Line.A")->setTap(2.0);
        system.initialize();
        success *= isEqual(a->yp().getData()[0], -0.375, 1e-12);
        success *= isEqual(b->yp().getData()[0], 0.0, 1e-12);

        success *= throws<std::logic_error>([&]
                                            { ii1->getVariableIndex(); });
        success *= throws<std::logic_error>([&]
                                            { ii1->init(1.0); });

        SignalIn<ScalarT, IdxT>  direct;
        SignalOut<ScalarT, IdxT> duplicate;
        success *= throws<std::runtime_error>([&]
                                              { direct.connect(ii1); });
        success *= !direct.connected();
        success *= throws<std::runtime_error>([&]
                                              { duplicate.connect(ii1); });
        success *= !duplicate.connected();

        data.branch.front().signal_inputs[BranchSignalInputs::trip1] = 4;
        SystemModel<ScalarT, IdxT> invalid(data);
        success *= throws<std::runtime_error>([&]
                                              { invalid.allocate(); });

        // A branch cannot supply the voltage it needs to compute its current.
        data.branch.front().signal_inputs[BranchSignalInputs::trip1] = 1;
        data.bus[0].bus_type                                         = BusData<RealT, IdxT>::BusType::SIGNAL_VOLTAGE_IN;
        data.bus[0].signal_inputs                                    = {{BusSignalInputs::vr, 3}, {BusSignalInputs::vi, 4}};
        SystemModel<ScalarT, IdxT> cycle(data);
        success *= throws<std::runtime_error>([&]
                                              { cycle.allocate(); });
        return success.report(__func__);
      }

#ifdef GRIDKIT_ENABLE_ENZYME
      TestOutcome relayJacobian()
      {
        using namespace PhasorDynamics;
        TestStatus success = true;
        using BusType      = typename BusData<RealT, IdxT>::BusType;
        for (auto type : {BusType::DEFAULT, BusType::SLACK, BusType::SIGNAL_VOLTAGE_IN})
        {
          auto data            = relayNetwork();
          data.bus[0].bus_type = type;

          // A's trip affects travel both directly and through branch current.
          data.inverse_time_relay.front().parameters[Relay::InverseTimeRelayParameters::pickup] = 0.8;
          if (type == BusType::SIGNAL_VOLTAGE_IN)
          {
            // The voltage at bus 1 belongs to bus 3. Its columns must follow the signals.
            data.signal.insert(data.signal.end(), {{"vr", 31}, {"vi", 32}, {"ir", 33}, {"ii", 34}});
            auto& source                                          = data.constant_source.emplace_back();
            source.parameters[ConstantSignalSourceParameters::Sr] = 0.0;
            source.parameters[ConstantSignalSourceParameters::Si] = 0.0;
            source.signal_outputs                                 = {{ConstantSignalSourceSignalOutputs::sr, 33},
                                                                     {ConstantSignalSourceSignalOutputs::si, 34}};
            auto& bus                                             = data.bus.emplace_back();
            bus.bus_id                                            = 3;
            bus.bus_type                                          = BusType::SIGNAL_VOLTAGE_OUT;
            bus.signal_inputs                                     = {{BusSignalInputs::ir, 33}, {BusSignalInputs::ii, 34}};
            bus.signal_outputs                                    = {{BusSignalOutputs::vr, 31}, {BusSignalOutputs::vi, 32}};
            data.bus[0].signal_inputs                             = {{BusSignalInputs::vr, 31}, {BusSignalInputs::vi, 32}};
          }
          SystemModel<ScalarT, IdxT>                      sys(data);
          SystemModel<DependencyTracking::Variable, IdxT> ref(data);
          sys.allocate();
          ref.allocate();
          sys.initialize();
          ref.initialize();
          sys.updateTime(0.0, 7.0);
          ref.updateTime(0.0, 7.0);
          sys.evaluateResidual();
          sys.evaluateJacobian();
          const auto nnz = sys.nnz();

          // Exercise both input components and a derivative that was zero at initialization.
          if (type == BusType::DEFAULT)
          {
            sys.getBus(2)->Vi() = 0.12;
            ref.getBus(2)->Vi().setValue(0.12);
          }
          for (const auto* label : {"InverseTimeRelay_A", "InverseTimeRelay_B"})
          {
            auto* relay             = sys.getComponent(label);
            auto* other             = ref.getComponent(label);
            relay->y().getData()[0] = 0.4;
            relay->y().getData()[1] = 0.5;
            other->y().getData()[0].setValue(0.4);
            other->y().getData()[1].setValue(0.5);
          }
          sys.evaluateResidual();
          sys.evaluateJacobian();
          ref.evaluateResidual();
          ref.evaluateJacobian();
          success          *= sys.nnz() == nnz;
          auto       a      = MapFromCsr(sys.getCsrJacobian());
          auto       b      = MapFromCsr(ref.getCsrJacobian());
          const auto x      = sys.getComponent("InverseTimeRelay_A")->getResidualIndex(0);
          const auto ii2    = sys.getBus(2)->getResidualIndex(1);
          const auto vr2    = sys.getBus(2)->getVariableIndex(0);
          const auto trip1  = sys.getComponent("InverseTimeRelay_A")->getVariableIndex(1);
          success          *= std::abs(a[x][vr2]) > 0.1;
          success          *= isEqual(a[ii2][vr2], 2.5, 1e-12);
          if (type == BusType::SIGNAL_VOLTAGE_IN)
          {
            const auto vr3  = sys.getBus(3)->getVariableIndex(0);
            success        *= isEqual(a[ii2][vr3], -2.5, 1e-12);
            success        *= isEqual(a[x][vr3], -a[x][vr2], 1e-12);
          }
          success *= isEqual(a[ii2][trip1], 0.5 * Math::MU<double>, 1e-12);
          for (size_t row = 0; row < sys.size(); ++row)
          {
            for (size_t col = 0; col < sys.size(); ++col)
            {
              success *= isEqual(a[row][col], b[row][col], 1e-10);
            }
          }
        }
        return success.report(__func__);
      }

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
