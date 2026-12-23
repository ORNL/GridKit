#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <GridKit/AutomaticDifferentiation/DependencyTracking/Variable.hpp>
#include <GridKit/Definitions.hpp>
#include <GridKit/Model/PhasorDynamics/Branch/Branch.hpp>
#include <GridKit/Model/PhasorDynamics/Branch/BranchData.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/Bus.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/BusInfinite.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REECB/Reecb.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/REGCA/Regca.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESDC1A/Esdc1a.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/GASTPTI/GastPti.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/HYGOV/Hygov.hpp>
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

      /**
       * @brief Compare the Hessian with central differences of the Jacobian
       *
       * The unconnected inputs are variables. The points are at rest, away from
       * rest, and with variables at or beyond their limits.
       */
      TestOutcome hessian()
      {
        TestStatus success = true;

        // Governor pref and exciter vref, valve and field voltage beyond their limits
        success *= hasHessian(steadyStateData(), 2, {{"Tgov1_GV1", 1, 1.1}, {"SexsPti_EX1", 1, 5.1}});

        return success.report(__func__);
      }

      /// Machines and controls at or beyond the gate, valve, and regulator limits
      TestOutcome machineHessian()
      {
        using Esdc1a  = PhasorDynamics::Exciter::Esdc1aInternalVariables;
        using GastPti = PhasorDynamics::Governor::GastPtiInternalVariables;
        using Hygov   = PhasorDynamics::Governor::HygovInternalVariables;

        TestStatus success = true;

        // References of the four controls, field of GN2, and power of GN3
        success *= hasHessian(machineData(),
                              6,
                              {{"Hygov_GV1", static_cast<IdxT>(Hygov::G), 1.0},
                               {"GastPti_GV2", static_cast<IdxT>(GastPti::XVALVE), 1.1},
                               {"Esdc1a_EX3", static_cast<IdxT>(Esdc1a::VR), 5.1}});

        return success.report(__func__);
      }

      /// Converters with each current priority, under low voltage and beyond the current limit
      TestOutcome converterHessian()
      {
        using Reecb = PhasorDynamics::Controller::ReecbInternalVariables;
        using Regca = PhasorDynamics::Converter::RegcaInternalVariables;

        TestStatus success = true;

        // Three references of the plant, one of its converter, and three of the other
        success *= hasHessian(converterData(),
                              7,
                              {{"Regca_CV1", static_cast<IdxT>(Regca::VM), 0.6},
                               {"Regca_CV1", static_cast<IdxT>(Regca::VT), 0.7},
                               {"Regca_CV2", static_cast<IdxT>(Regca::IP), -0.3},
                               {"Reecb_EC1", static_cast<IdxT>(Reecb::IQCMD), 1.3},
                               {"Reecb_EC2", static_cast<IdxT>(Reecb::IPCMD), 1.3}});

        return success.report(__func__);
      }

    private:
      /// Value of one variable of a component
      struct VariableValue
      {
        std::string component;
        IdxT        variable;
        RealT       value;
      };

      /**
       * @brief Check the Hessian at rest, away from rest, and with `limits` applied
       *
       * @param[in] data - System
       * @param[in] num_inputs - Number of unconnected inputs that are variables
       * @param[in] limits - Values at or beyond the limits
       */
      static bool hasHessian(const PhasorDynamics::SystemModelData<RealT, IdxT>& data,
                             const size_t                                        num_inputs,
                             const std::vector<VariableValue>&                   limits)
      {
        PhasorDynamics::SystemModel<ScalarT, IdxT> system(data);
        system.setInputVariables();
        if (system.allocate() != 0 || system.inputVariables().size() != num_inputs)
        {
          std::cerr << "Allocation failed or the system has " << system.inputVariables().size() << " input variables\n";
          return false;
        }

        const IdxT n = system.size();

        std::vector<RealT> lambda(n);
        for (IdxT i = 0; i < n; ++i)
        {
          lambda[i] = std::cos(static_cast<RealT>(i));
        }

        std::vector<RealT> rest(system.y().getData(), system.y().getData() + n);
        for (const auto* input : system.inputVariables())
        {
          rest.push_back(input->readSignal());
        }

        auto moving = rest;
        for (size_t j = 0; j < moving.size(); ++j)
        {
          moving[j] += 0.1 * std::sin(static_cast<RealT>(j) + 1.0);
        }

        auto limited = rest;
        for (const auto& limit : limits)
        {
          limited[system.getComponent(limit.component)->getVariableIndex(limit.variable)] = limit.value;
        }

        bool success = true;
        for (const auto& point : {rest, moving, limited})
        {
          success = isHessian(system, point, lambda) && success;
        }
        return success;
      }

      /// A machine with saturation, its controls, and a load at the other end of a branch
      static PhasorDynamics::SystemModelData<RealT, IdxT> steadyStateData()
      {
        std::istringstream stream(R"({
          "header": {"format_version": 0.2, "format_revision": 0, "case_name": "TwoBus", "case_description": "", "case_comments": ""},
          "params": {"freq_base": 60.0, "va_base": 1.0e8},
          "buses": [{"number": 1, "class": "Bus", "name": "Bus_1", "params": {"kv": 100.0}},
                    {"number": 2, "class": "Bus", "name": "Bus_2", "params": {"kv": 100.0}}],
          "signals": [{"signal_id": 1, "name": "pmech"}, {"signal_id": 2, "name": "efd"}, {"signal_id": 3, "name": "speed"}],
          "devices": [
            {"class": "Branch", "id": "BR1", "ports": {"bus1": 1, "bus2": 2}, "params": {"R": 0.01, "X": 0.1, "G": 0.0, "B": 0.02}},
            {"class": "Genrou", "id": "GN1", "ports": {"bus": 1, "pmech": 1, "efd": 2, "speed": 3}, "params": {"S10": 0.1, "S12": 0.5, "D": 1.0}},
            {"class": "Tgov1", "id": "GV1", "ports": {"pmech": 1, "speed": 3}, "params": {"Trate": 100.0, "R": 0.05, "T1": 0.5, "T2": 1.0, "T3": 2.0, "Pvmax": 1.0, "Pvmin": 0.0, "Dt": 0.1}},
            {"class": "SexsPti", "id": "EX1", "ports": {"bus": 1, "efd": 2}, "params": {"Ta": 1.0, "Tb": 8.0, "Te": 0.05, "K": 100.0, "Efdmax": 5.0, "Efdmin": -4.0}},
            {"class": "LoadZIP", "id": "LD1", "ports": {"bus": 2}, "params": {"alphaI": 0.3, "alphaP": 0.2}}]
        })");

        auto data = PhasorDynamics::parseSystemModelData(stream);

        data.genrou[0].initial_values[PhasorDynamics::GenrouInitialValues::ir]          = 0.5;
        data.genrou[0].initial_values[PhasorDynamics::GenrouInitialValues::ii]          = -0.1;
        data.gov[0].initial_values[PhasorDynamics::Governor::Tgov1InitialValues::pmech] = 0.5;
        data.gov[0].initial_values[PhasorDynamics::Governor::Tgov1InitialValues::pref]  = 0.025;
        data.loadzip[0].initial_values[PhasorDynamics::LoadZIPInitialValues::ir]        = -0.5;
        data.loadzip[0].initial_values[PhasorDynamics::LoadZIPInitialValues::ii]        = 0.1;
        return data;
      }

      /// Three machines, their controls, and an impedance
      static PhasorDynamics::SystemModelData<RealT, IdxT> machineData()
      {
        std::istringstream stream(R"({
          "header": {"format_version": 0.2, "format_revision": 0, "case_name": "Machines", "case_description": "", "case_comments": ""},
          "params": {"freq_base": 60.0, "va_base": 1.0e8},
          "buses": [{"number": 1, "class": "Bus", "name": "Bus_1", "params": {"kv": 100.0}},
                    {"number": 2, "class": "Bus", "name": "Bus_2", "params": {"kv": 100.0}}],
          "signals": [{"signal_id": 1, "name": "pmech1"}, {"signal_id": 2, "name": "efd1"}, {"signal_id": 3, "name": "speed1"}, {"signal_id": 4, "name": "vs1"},
                      {"signal_id": 5, "name": "pmech2"}, {"signal_id": 6, "name": "speed2"}, {"signal_id": 7, "name": "efd3"}, {"signal_id": 8, "name": "speed3"}],
          "devices": [
            {"class": "Branch", "id": "BR1", "ports": {"bus1": 1, "bus2": 2}, "params": {"R": 0.01, "X": 0.1, "G": 0.0, "B": 0.02}},
            {"class": "Gensal", "id": "GN1", "ports": {"bus": 1, "pmech": 1, "efd": 2, "speed": 3}, "params": {"H": 3.0, "D": 1.0, "Ra": 0.01, "Tdop": 7.0, "Tdopp": 0.04, "Tqopp": 0.05, "Xd": 2.1, "Xdp": 0.2, "Xdpp": 0.18, "Xq": 0.5, "Xl": 0.15, "S10": 0.1, "S12": 0.5, "mva": 200.0}},
            {"class": "Hygov", "id": "GV1", "ports": {"pmech": 1, "speed": 3}, "params": {"Trate": 200.0, "Rperm": 0.05, "Rtemp": 0.5, "Tr": 5.0, "Tf": 0.05, "Tg": 0.5, "Velm": 0.2, "Gmax": 1.0, "Gmin": 0.0, "Tw": 1.0, "At": 1.2, "Dturb": 0.5, "Qnl": 0.1}},
            {"class": "Ieeet1", "id": "EX1", "ports": {"bus": 1, "efd": 2, "speed": 3, "vs": 4}, "params": {"Tr": 0.02, "Ka": 50.0, "Ta": 0.04, "Ke": 1.0, "Te": 0.6, "Kf": 0.09, "Tf": 1.5, "Vrmin": -5.0, "Vrmax": 5.0, "E1": 2.8, "E2": 3.4, "Se1": 0.04, "Se2": 0.3, "Ispdlim": 1.0}},
            {"class": "Ieeest", "id": "ST1", "ports": {"input": 3, "output": 4}, "params": {"A1": 0.1, "A2": 0.01, "A3": 0.0, "A4": 0.0, "A5": 0.0, "A6": 0.0, "T1": 1.0, "T2": 0.05, "T3": 3.0, "T4": 0.5, "T5": 10.0, "T6": 10.0, "Ks": 1.0, "Lsmin": -0.2, "Lsmax": 0.2, "Vcl": 0.0, "Vcu": 0.0, "Tdelay": 0.0}},
            {"class": "GenClassical", "id": "GN2", "ports": {"bus": 2, "pmech": 5, "speed": 6}, "params": {"H": 3.0, "D": 1.0, "Ra": 0.01, "Xdp": 0.2}},
            {"class": "GastPti", "id": "GV2", "ports": {"pmech": 5, "speed": 6}, "params": {"Trate": 100.0, "R": 0.05, "T1": 0.4, "T2": 0.1, "T3": 3.0, "At": 1.0, "Kt": 2.0, "Vmax": 1.0, "Vmin": 0.0, "Dturb": 0.1}},
            {"class": "Genrou", "id": "GN3", "ports": {"bus": 2, "efd": 7, "speed": 8}, "params": {"S10": 0.1, "S12": 0.5}},
            {"class": "Esdc1a", "id": "EX3", "ports": {"bus": 2, "efd": 7, "speed": 8}, "params": {"Tr": 0.02, "Ka": 40.0, "Ta": 0.1, "Tb": 1.0, "Tc": 0.5, "Vrmax": 5.0, "Vrmin": -5.0, "Ke": 1.0, "Te": 0.5, "Kf": 0.05, "Tf1": 0.7, "Spdmlt": true, "E1": 2.8, "Se1": 0.04, "E2": 3.7, "Se2": 0.3, "UEL": 2, "exclim": true}},
            {"class": "LoadZ", "id": "LD1", "ports": {"bus": 2}, "params": {"R": 0.6, "X": 0.2}}]
        })");

        auto data = PhasorDynamics::parseSystemModelData(stream);

        data.gensal[0].initial_values[PhasorDynamics::GensalInitialValues::ir]             = 0.5;
        data.gensal[0].initial_values[PhasorDynamics::GensalInitialValues::ii]             = -0.1;
        data.genclassical[0].initial_values[PhasorDynamics::GenClassicalInitialValues::ir] = 0.5;
        data.genclassical[0].initial_values[PhasorDynamics::GenClassicalInitialValues::ii] = -0.1;
        data.genrou[0].initial_values[PhasorDynamics::GenrouInitialValues::ir]             = 0.5;
        data.genrou[0].initial_values[PhasorDynamics::GenrouInitialValues::ii]             = -0.1;

        data.hygov[0].initial_values[PhasorDynamics::Governor::HygovInitialValues::pref]      = 0.0308875;
        data.gastpti[0].initial_values[PhasorDynamics::Governor::GastPtiInitialValues::pref]  = 0.5026;
        data.gastpti[0].initial_values[PhasorDynamics::Governor::GastPtiInitialValues::pmech] = 0.5026;
        data.esdc1a[0].initial_values[PhasorDynamics::Exciter::Esdc1aInitialValues::vref]     = 1.038712079394089;
        return data;
      }

      /// Two converters behind a branch from an infinite bus, the first under a plant controller
      static PhasorDynamics::SystemModelData<RealT, IdxT> converterData()
      {
        std::istringstream stream(R"({
          "header": {"format_version": 0.2, "format_revision": 0, "case_name": "Converters", "case_description": "", "case_comments": ""},
          "params": {"freq_base": 60.0, "va_base": 1.0e8},
          "buses": [{"number": 1, "class": "BusInfinite", "name": "Bus_1", "params": {"kv": 100.0}},
                    {"number": 2, "class": "Bus", "name": "Bus_2", "params": {"kv": 100.0}}],
          "signals": [{"signal_id": 1, "name": "ipcmd1"}, {"signal_id": 2, "name": "iqcmd1"}, {"signal_id": 3, "name": "ir1"}, {"signal_id": 4, "name": "ii1"},
                      {"signal_id": 5, "name": "p1"}, {"signal_id": 6, "name": "q1"}, {"signal_id": 7, "name": "qext1"}, {"signal_id": 8, "name": "pext1"},
                      {"signal_id": 9, "name": "ipcmd2"}, {"signal_id": 10, "name": "iqcmd2"}, {"signal_id": 11, "name": "p2"}, {"signal_id": 12, "name": "q2"}],
          "devices": [
            {"class": "Branch", "id": "BR1", "ports": {"bus1": 1, "bus2": 2}, "params": {"R": 0.01, "X": 0.1, "G": 0.0, "B": 0.02}},
            {"class": "Regca", "id": "CV1", "ports": {"bus": 2, "ipcmd": 1, "iqcmd": 2, "ir": 3, "ii": 4, "pbranch": 5, "qbranch": 6}, "params": {"mva": 100.0, "Tg": 0.02, "TM": 0.02, "Rqmax": 10.0, "Rqmin": -10.0, "Rpmax": 10.0, "sL": true, "IL1": 1.2, "VL0": 0.4, "VL1": 0.9, "VA0": 0.4, "VA1": 0.8, "Vhvmax": 1.2}},
            {"class": "Reecb", "id": "EC1", "ports": {"bus": 2, "ipcmd": 1, "iqcmd": 2, "pe": 5, "qgen": 6, "qext": 7, "pref": 8}, "params": {"mva": 100.0, "PfFlag": false, "VFlag": true, "QFlag": true, "Pqflag": false, "Trv": 0.02, "Tp": 0.02, "Vdip": 0.5, "Vup": 1.5, "dbd1": -0.05, "dbd2": 0.05, "kqv": 1.0, "Iql1": -1.0, "Iqh1": 1.0, "Qmax": 0.8, "Qmin": -0.8, "Kqp": 1.0, "Kqi": 1.0, "Vmax": 1.2, "Vmin": 0.8, "Kvp": 2.0, "Kvi": 5.0, "Tiq": 0.02, "Tpord": 0.02, "dPmax": 10.0, "dPmin": -10.0, "Pmax": 1.0, "Pmin": 0.0, "Imax": 1.2}},
            {"class": "Repca", "id": "PC1", "ports": {"bus": 2, "ir": 3, "ii": 4, "p": 5, "q": 6, "qext": 7, "pext": 8}, "params": {"mva": 100.0, "VcompFlag": true, "RefFlag": true, "Freqflag": true, "Tfltr": 0.02, "Vfrz": 0.3, "Rc": 0.01, "Xc": 0.1, "Kc": 0.02, "dbdlow": -0.01, "dbdupper": 0.01, "emax": 1.0, "emin": -1.0, "Kp": 1.0, "Ki": 5.0, "Qmax": 0.8, "Qmin": -0.8, "Tft": 0.1, "Tfv": 0.05, "Tp": 0.02, "fdbd1": -0.01, "fdbd2": 0.01, "Ddn": 20.0, "Dup": 20.0, "femax": 1.0, "femin": -1.0, "Kpg": 1.0, "Kig": 2.0, "Pmax": 1.0, "Pmin": 0.0, "Tlag": 0.05}},
            {"class": "Regca", "id": "CV2", "ports": {"bus": 2, "ipcmd": 9, "iqcmd": 10, "pbranch": 11, "qbranch": 12}, "params": {"mva": 200.0, "Tg": 0.02, "TM": 0.02, "Rqmax": 10.0, "Rqmin": -10.0, "Rpmax": 10.0, "sL": false, "IL1": 1.2, "VL0": 0.4, "VL1": 0.9, "VA0": 0.4, "VA1": 0.8, "Vhvmax": 1.2}},
            {"class": "Reecb", "id": "EC2", "ports": {"bus": 2, "ipcmd": 9, "iqcmd": 10, "pe": 11, "qgen": 12}, "params": {"mva": 200.0, "PfFlag": true, "VFlag": true, "QFlag": false, "Pqflag": true, "Trv": 0.02, "Tp": 0.02, "Vdip": 0.5, "Vup": 1.5, "dbd1": -0.05, "dbd2": 0.05, "kqv": 1.0, "Iql1": -1.0, "Iqh1": 1.0, "Qmax": 0.8, "Qmin": -0.8, "Kqp": 1.0, "Kqi": 1.0, "Vmax": 1.2, "Vmin": 0.8, "Kvp": 2.0, "Kvi": 5.0, "Tiq": 0.02, "Tpord": 0.02, "dPmax": 10.0, "dPmin": -10.0, "Pmax": 1.0, "Pmin": 0.0, "Imax": 1.2}}]
        })");

        auto data = PhasorDynamics::parseSystemModelData(stream);

        for (auto& converter : data.regca)
        {
          converter.initial_values[PhasorDynamics::Converter::RegcaInitialValues::ir] = 0.5;
          converter.initial_values[PhasorDynamics::Converter::RegcaInitialValues::ii] = -0.1;

          converter.initial_values[PhasorDynamics::Converter::RegcaInitialValues::ipcmd] = 0.5;
          converter.initial_values[PhasorDynamics::Converter::RegcaInitialValues::iqcmd] = 0.1;
        }
        for (auto& controller : data.reecb)
        {
          controller.initial_values[PhasorDynamics::Controller::ReecbInitialValues::qext]   = 0.1;
          controller.initial_values[PhasorDynamics::Controller::ReecbInitialValues::pfaref] = std::atan(0.2);
          controller.initial_values[PhasorDynamics::Controller::ReecbInitialValues::pref]   = 0.5;
        }
        data.repca[0].initial_values[PhasorDynamics::Controller::RepcaInitialValues::vref] = 0.9862180286326143;
        data.repca[0].initial_values[PhasorDynamics::Controller::RepcaInitialValues::pref] = 0.5;
        return data;
      }

      /// Set the state, then the inputs, of `system` and evaluate its residual
      static void evaluateAt(PhasorDynamics::SystemModel<ScalarT, IdxT>& system, const std::vector<RealT>& point)
      {
        std::copy_n(point.begin(), system.size(), system.y().getData());
        system.y().setDataUpdated();
        for (size_t k = 0; k < system.inputVariables().size(); ++k)
        {
          system.inputVariables()[k]->writeValue(point[system.size() + k]);
        }
        system.evaluateResidual();
      }

      /// Gradient of the residual weighted by `lambda`
      static std::vector<RealT> weightedGradient(PhasorDynamics::SystemModel<ScalarT, IdxT>& system,
                                                 const std::vector<RealT>&                   point,
                                                 const std::vector<RealT>&                   lambda)
      {
        evaluateAt(system, point);
        system.evaluateJacobian();

        auto*        jacobian = system.getCsrJacobian();
        const IdxT*  row_ptrs = jacobian->getRowData();
        const IdxT*  cols     = jacobian->getColData();
        const RealT* values   = jacobian->getValues();

        std::vector<RealT> gradient(point.size());
        for (IdxT row = 0; row < system.size(); ++row)
        {
          for (IdxT k = row_ptrs[row]; k < row_ptrs[row + 1]; ++k)
          {
            gradient[cols[k]] += lambda[row] * values[k];
          }
        }
        return gradient;
      }

      static bool isHessian(PhasorDynamics::SystemModel<ScalarT, IdxT>& system,
                            const std::vector<RealT>&                   point,
                            const std::vector<RealT>&                   lambda)
      {
        constexpr RealT step{1.0e-6};
        constexpr RealT tolerance{1.0e-5};

        const size_t size = point.size();

        evaluateAt(system, point);
        bool success = system.evaluateHessian(lambda.data()) == 0;

        std::vector<RealT> hessian(size * size);
        const auto&        entries = system.hessianEntries();
        for (size_t k = 0; k < entries.values.size(); ++k)
        {
          hessian[entries.rows[k] * size + entries.cols[k]] += entries.values[k];
        }

        for (size_t col = 0; col < size; ++col)
        {
          auto shifted     = point;
          shifted[col]     = point[col] + step;
          const auto above = weightedGradient(system, shifted, lambda);
          shifted[col]     = point[col] - step;
          const auto below = weightedGradient(system, shifted, lambda);

          for (size_t row = col; row < size; ++row)
          {
            const RealT difference = (above[row] - below[row]) / (2.0 * step);
            const RealT value      = hessian[row * size + col];
            if (!isEqual(value, difference, tolerance))
            {
              std::cerr << "Hessian (" << row << ", " << col << ") is " << value << ", expected " << difference << "\n";
              success = false;
            }
          }
        }
        return success;
      }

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
