#pragma once

#include <cstddef>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>

#include <GridKit/AutomaticDifferentiation/DependencyTracking/Variable.hpp>
#include <GridKit/Definitions.hpp>
#include <GridKit/Model/PhasorDynamics/Branch/Branch.hpp>
#include <GridKit/Model/PhasorDynamics/Branch/BranchData.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/Bus.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/BusInfinite.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/BusSignalVoltageIn/BusSignalVoltageIn.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/BusSignalVoltageOut/BusSignalVoltageOut.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Load/LoadZ/LoadZ.hpp>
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

      class StatusComponent final : public ComponentT
      {
      public:
        using ComponentT::h_indices_;
        using ComponentT::w_;
        using ComponentT::w_indices_;
        using ComponentT::w_size_;

        const Signals::SignalConnector<ScalarT, IdxT>* input{nullptr};
        int                                            initialization_status{0};
        bool                                           fail_residual{false};
        int                                            residual_status{0};
        int                                            jacobian_status{0};
        int                                            gather_calls{0};
        int                                            residual_calls{0};
        int                                            scatter_calls{0};
        int                                            jacobian_calls{0};

        explicit StatusComponent(IdxT h_size = 0)
        {
          this->size_   = 1;
          this->h_size_ = h_size;
        }

        int setGridKitComponentID(IdxT component_id) override final
        {
          this->gridkit_component_id_ = component_id;
          return 0;
        }

        Model::ConfigurationChecks verify() const override final
        {
          return {};
        }

        int initialize() override final
        {
          return initialization_status;
        }

        int tagDifferentiable() override final
        {
          return 0;
        }

        int setAbsoluteTolerance(RealT) override final
        {
          return 0;
        }

        int setIndices() override final
        {
          if (input)
          {
            w_indices_.getData()[0] = input->getVariableIndex();
            w_indices_.setDataUpdated();
          }
          return 0;
        }

        void gather() override final
        {
          ++gather_calls;
          if (input)
          {
            w_.getData()[0] = input->read();
            w_.setDataUpdated();
          }
        }

        int evaluateResidual() override final
        {
          ++residual_calls;
          if (fail_residual)
          {
            throw std::runtime_error("Test residual failed");
          }
          return residual_status;
        }

        void scatter() override final
        {
          ++scatter_calls;
        }

        int evaluateJacobian() override final
        {
          ++jacobian_calls;
          if (jacobian_status != 0)
          {
            return jacobian_status;
          }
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
        auto line = data.add(PhasorDynamics::BRANCH_MANIFEST, "1");

        // Branch 0-1
        line.set(BranchBuses::bus1, data.bus[0].bus_id);
        line.set(BranchBuses::bus2, data.bus[1].bus_id);
        line.set(BranchParameters::R, 2.0);
        line.set(BranchParameters::X, 4.0);
        line.set(BranchParameters::G, 0.2);
        line.set(BranchParameters::B, 1.2);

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
        // Repeated local allocation must not count a bus current twice.
        success *= branch.allocate() == 0;
        system.initialize();
        system.evaluateResidual();

        success *= isEqual(bus1.Ir(), Ir1);
        success *= isEqual(bus1.Ii(), Ii1);
        success *= isEqual(bus2.Ir(), Ir2);
        success *= isEqual(bus2.Ii(), Ii2);

        return success.report(__func__);
      }

#ifdef GRIDKIT_ENABLE_ENZYME
      /// A branch and load on a voltage inlet depend on the source bus columns.
      TestOutcome signalVoltageJacobian()
      {
        using namespace PhasorDynamics;
        TestStatus success = true;

        ScalarT                                 zero{0.0};
        IdxT                                    fixed = INVALID_INDEX<IdxT>;
        Signals::SignalConnector<ScalarT, IdxT> vr, vi, current;
        current.link(&zero, &fixed);

        Bus<ScalarT, IdxT>                 bus(0.8, 0.0);
        BusSignalVoltageOut<ScalarT, IdxT> source(1.0, 0.0);
        source.getPorts().in[BusSignalInputs::ir].connect(&current);
        source.getPorts().in[BusSignalInputs::ii].connect(&current);
        source.getPorts().out[BusSignalOutputs::vr].connect(&vr);
        source.getPorts().out[BusSignalOutputs::vi].connect(&vi);
        BusSignalVoltageIn<ScalarT, IdxT> terminal;
        terminal.getPorts().in[BusSignalInputs::vr].connect(&vr);
        terminal.getPorts().in[BusSignalInputs::vi].connect(&vi);

        Branch<ScalarT, IdxT> branch(branchData(1.0, 1.0, 0.0, 0.0));
        branch.getBusPorts()[BranchBuses::bus1].connect(&terminal);
        branch.getBusPorts()[BranchBuses::bus2].connect(&bus);
        LoadZ<ScalarT, IdxT> load(loadZData(1.0, 1.0));
        load.getBusPorts()[LoadZBuses::bus].connect(&terminal);

        SystemModel<ScalarT, IdxT> system;
        system.addBus(&bus);
        system.addBus(&source);
        system.addBus(&terminal);
        system.addComponent(&branch);
        system.addComponent(&load);
        success *= system.allocate() == 0;
        success *= system.size() == 6;
        success *= system.evaluateJacobian() == 0;

        // Columns 0-1 are local, 2-3 supply the voltage, 4-5 are load currents.
        const auto rows  = MapFromCsr(system.getCsrJacobian());
        success         *= isEqual(rows[0], {{0, -0.5}, {1, -0.5}, {2, 0.5}, {3, 0.5}});
        success         *= isEqual(rows[1], {{0, 0.5}, {1, -0.5}, {2, -0.5}, {3, 0.5}});
        success         *= isEqual(rows[4], {{2, 0.5}, {3, 0.5}, {4, 1.0}});
        success         *= isEqual(rows[5], {{2, -0.5}, {3, 0.5}, {5, 1.0}});

        return success.report(__func__);
      }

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

      /// Assemble classes in library order, retaining case order within a class.
      TestOutcome deviceOrder()
      {
        using namespace PhasorDynamics;
        TestStatus                   success = true;
        SystemModelData<RealT, IdxT> data;
        data.bus.resize(2);
        data.bus[0].bus_type = BusData<RealT, IdxT>::BusType::DEFAULT;
        data.bus[1].bus_type = data.bus[0].bus_type;
        data.bus[1].bus_id   = 1;

        auto load                   = loadZData(1.0, 0.0);
        load.buses[LoadZBuses::bus] = 1;
        load.disambiguation_string  = "B";
        data.add(LOADZ_MANIFEST, load);
        auto line                     = branchData(1.0, 0.0, 0.0, 0.0);
        line.buses[BranchBuses::bus1] = 0;
        line.buses[BranchBuses::bus2] = 1;
        line.disambiguation_string    = "L";
        data.add(BRANCH_MANIFEST, line);
        load.disambiguation_string = "A";
        data.add(LOADZ_MANIFEST, load);

        SystemModel<ScalarT, IdxT> system(data);
        success *= system.getComponent(0) == system.getBranch("L");
        success *= system.getComponent(1) == system.getComponent("LoadZ_B");
        success *= system.getComponent(2) == system.getComponent("LoadZ_A");
        return success.report(__func__);
      }

      /// Evaluate branches in parallel and sum their currents in device order.
      TestOutcome sharedBusAssembly()
      {
        constexpr IdxT                               count   = 512;
        TestStatus                                   success = true;
        PhasorDynamics::SystemModelData<RealT, IdxT> data;
        data.bus.resize(count + 1);
        data.bus[0].bus_type = PhasorDynamics::BusData<RealT, IdxT>::BusType::DEFAULT;
        for (IdxT i = 1; i <= count; ++i)
        {
          data.bus[i].bus_id              = i;
          data.bus[i].bus_type            = data.bus[0].bus_type;
          auto branch                     = branchData(1.0, 0.0, 0.0, 0.0);
          branch.disambiguation_string    = std::to_string(i);
          branch.buses[BranchBuses::bus1] = 0;
          branch.buses[BranchBuses::bus2] = i;
          data.add(PhasorDynamics::BRANCH_MANIFEST, branch);
        }

        PhasorDynamics::SystemModel<ScalarT, IdxT> system(data);
        success      *= system.allocate() == 0;
        success      *= system.initialize() == 0;
        auto* center  = system.getBus(0);
        auto* y0      = center->y().getData();
        y0[0]         = 1.0;
        y0[1]         = 0.0;
        success      *= center->setFault(true, 1.0, 0.0) == 0;

        for (const RealT scale : {0.001, -0.002, 0.001})
        {
          ScalarT ir = -1.0;
          ScalarT ii = 0.0;
          for (IdxT i = 1; i <= count; ++i)
          {
            auto* y  = system.getBus(i)->y().getData();
            y[0]     = 1.0 + scale * static_cast<RealT>(i);
            y[1]     = -scale * static_cast<RealT>(i);
            ir      += y[0] - y0[0];
            ii      += y[1];
          }
          success *= system.evaluateResidual() == 0;
          success *= center->Ir() == ir;
          success *= center->Ii() == ii;
          for (IdxT i = 1; i <= count; ++i)
          {
            auto*       bus  = system.getBus(i);
            const auto* y    = bus->y().getData();
            success         *= bus->Ir() == y0[0] - y[0];
            success         *= bus->Ii() == -y[1];
          }
        }
        return success.report(__func__);
      }

      /// A consumer listed first must see this evaluation's published balance.
      TestOutcome signalBusAssembly()
      {
        using namespace PhasorDynamics;
        TestStatus                              success = true;
        Signals::SignalConnector<ScalarT, IdxT> vr, vi, ir, ii;
        BusSignalVoltageOut<ScalarT, IdxT>      out(1.0, 0.0);
        BusSignalVoltageIn<ScalarT, IdxT>       in;
        out.getPorts().out.template get<BusSignalOutputs::vr>().connect(&vr);
        out.getPorts().out.template get<BusSignalOutputs::vi>().connect(&vi);
        in.getPorts().in.template get<BusSignalInputs::vr>().connect(&vr);
        in.getPorts().in.template get<BusSignalInputs::vi>().connect(&vi);
        in.getPorts().out.template get<BusSignalOutputs::ir>().connect(&ir);
        in.getPorts().out.template get<BusSignalOutputs::ii>().connect(&ii);
        out.getPorts().in.template get<BusSignalInputs::ir>().connect(&ir);
        out.getPorts().in.template get<BusSignalInputs::ii>().connect(&ii);

        LoadZ<ScalarT, IdxT> remote(loadZData(1.0, 1.0));
        LoadZ<ScalarT, IdxT> local(loadZData(1.0, 1.0));
        remote.getBusPorts().template get<LoadZBuses::bus>().connect(&in);
        local.getBusPorts().template get<LoadZBuses::bus>().connect(&out);

        // A non-bus entry in h_ separates the two current pairs.
        StatusComponent extra(1);
        extra.w_size_ = 1;
        extra.input   = &ir;
        SystemModel<ScalarT, IdxT> system;
        system.addBus(&out);
        system.addBus(&in);
        system.addComponent(&remote);
        system.addComponent(&extra);
        system.addComponent(&local);
        success *= system.allocate() == 0;
        success *= system.couplingSize() == 5;

        const auto* h  = system.getCouplingResidual().getData();
        success       *= extra.getCouplingResidual().getData() == h + 2;
        success       *= local.getCouplingResidual().getData() == h + 3;

        success                *= system.initialize() == 0;
        local.y().getData()[0]  = 2.0;
        local.y().getData()[1]  = 3.0;
        local.y().setDataUpdated();

        for (const ScalarT value : {ScalarT{4.0}, ScalarT{-1.0}})
        {
          remote.y().getData()[0] = value;
          remote.y().getData()[1] = -value;
          remote.y().setDataUpdated();
          success *= system.evaluateResidual() == 0;
          success *= isEqual(extra.w_.getData()[0], value);
          success *= isEqual(in.Ir(), value);
          success *= isEqual(in.Ii(), -value);
          success *= isEqual(out.Ir(), value + 2.0);
          success *= isEqual(out.Ii(), 3.0 - value);
        }

#ifdef GRIDKIT_ENABLE_ENZYME
        // The remote load reads both voltage components from the source bus.
        success            *= system.evaluateJacobian() == 0;
        const auto  jac     = MapFromCsr(system.getCsrJacobian());
        const auto& row     = jac.at(remote.getResidualIndex(0));
        const auto  vr_col  = out.getVariableIndex(0);
        const auto  vi_col  = out.getVariableIndex(1);
        success            *= row.contains(vr_col) && isEqual(row.at(vr_col), RealT{0.5});
        success            *= row.contains(vi_col) && isEqual(row.at(vi_col), RealT{0.5});

        // The source balance includes the remote current and the local injection.
        for (IdxT i = 0; i < 2; ++i)
        {
          const auto& balance  = jac.at(out.getResidualIndex(i));
          success             *= isEqual(balance.at(remote.getVariableIndex(i)), RealT{1});
          success             *= isEqual(balance.at(local.getVariableIndex(i)), RealT{1});
        }
#endif
        // A terminal current can feed an outlet and a bus balance simultaneously.
        ScalarT                                 s2    = 0.0;
        IdxT                                    fixed = INVALID_INDEX<IdxT>;
        Signals::SignalConnector<ScalarT, IdxT> ir1, trip2;
        trip2.link(&s2, &fixed);
        BusInfinite<ScalarT, IdxT> slack(1.5, 0.0);
        Branch<ScalarT, IdxT>      branch(branchData(1.0, 0.0, 0.0, 0.0));
        branch.getBusPorts().template get<BranchBuses::bus1>().connect(&in);
        branch.getBusPorts().template get<BranchBuses::bus2>().connect(&slack);
        branch.getPorts().in[BranchSignalInputs::trip2].connect(&trip2);
        branch.getPorts().out[BranchSignalOutputs::ir1].connect(&ir1);
        system.addBus(&slack);
        system.addComponent(&branch);
        success                 *= system.allocate() == 0;
        success                 *= system.initialize() == 0;
        remote.y().getData()[0]  = 2.0;
        remote.y().setDataUpdated();
        success *= system.evaluateResidual() == 0;
        success *= ir1.getVariableIndex() != ir.getVariableIndex();
        success *= isEqual(ir1.read(), RealT{0.5});
        success *= isEqual(ir.read(), RealT{2.5});
        success *= isEqual(extra.w_.getData()[0], RealT{2.5});
#ifdef GRIDKIT_ENABLE_ENZYME
        success             *= system.evaluateJacobian() == 0;
        const auto combined  = MapFromCsr(system.getCsrJacobian());
        success             *= isEqual(combined.at(out.getResidualIndex(0)).at(out.getVariableIndex(0)), RealT{-1});
#endif
        // Tripping the far end removes just this branch from the current sum.
        s2       = 1.0;
        success *= system.evaluateResidual() == 0;
        success *= isEqual(ir1.read(), RealT{0});
        success *= isEqual(extra.w_.getData()[0], RealT{2});
        s2       = 0.0;
        success *= system.evaluateResidual() == 0;
        success *= isEqual(extra.w_.getData()[0], RealT{2.5});

        success *= branch.setInService(false) == 0;
#ifdef GRIDKIT_ENABLE_ENZYME
        // A direct Jacobian evaluation must refresh the current read by extra.
        success                 *= system.evaluateJacobian() == 0;
        success                 *= isEqual(ir.read(), RealT{2});
        const auto disconnected  = MapFromCsr(system.getCsrJacobian());
        success                 *= isEqual(disconnected.at(out.getResidualIndex(0)).at(out.getVariableIndex(0)), RealT{0});
#endif
        success *= system.evaluateResidual() == 0;
        success *= isEqual(ir1.read(), RealT{0});
        success *= isEqual(extra.w_.getData()[0], RealT{2});
        return success.report(__func__);
      }

      /// A computed current cannot supply the voltage used to compute itself.
      TestOutcome cyclicSignals()
      {
        using namespace PhasorDynamics;
        TestStatus                              success = true;
        Signals::SignalConnector<ScalarT, IdxT> vr, vi;
        BusSignalVoltageIn<ScalarT, IdxT>       in;
        BusInfinite<ScalarT, IdxT>              slack(1.0, 0.0);
        Branch<ScalarT, IdxT>                   branch(branchData(1.0, 0.0, 0.0, 0.0));
        branch.getBusPorts().template get<BranchBuses::bus1>().connect(&in);
        branch.getBusPorts().template get<BranchBuses::bus2>().connect(&slack);
        branch.getPorts().out.template get<BranchSignalOutputs::ir1>().connect(&vr);
        branch.getPorts().out.template get<BranchSignalOutputs::ii1>().connect(&vi);
        in.getPorts().in.template get<BusSignalInputs::vr>().connect(&vr);
        in.getPorts().in.template get<BusSignalInputs::vi>().connect(&vi);

        SystemModel<ScalarT, IdxT> system;
        system.addBus(&in);
        system.addBus(&slack);
        system.addComponent(&branch);
        const auto previous = Log::verbosity();
        Log::setVerbosity(Log::Verbosity::NONE);
        success *= throws<std::runtime_error>([&]
                                              { system.allocate(); });
        Log::setVerbosity(previous);
        return success.report(__func__);
      }

      TestOutcome reallocateAfterTopologyChange()
      {
        TestStatus success = true;

        PhasorDynamics::SystemModel<ScalarT, IdxT> system;
        PhasorDynamics::Bus<ScalarT, IdxT>         bus1(1.0, 0.0);
        PhasorDynamics::Bus<ScalarT, IdxT>         bus2(1.0, 0.0);
        PhasorDynamics::LoadZ<ScalarT, IdxT>       load(loadZData(1.0, 1.0));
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
        success               *= system.allocate() == 0;
        success               *= system.initialize() == 0;
        success               *= system.getCouplingResidual().getSize() == 6;
        success               *= load.getCouplingResidual().getData() == system.getCouplingResidual().getData();
        success               *= branch.getCouplingResidual().getData() == system.getCouplingResidual().getData() + 2;
        load.y().getData()[0]  = 3.0;
        load.y().getData()[1]  = 4.0;
        success               *= system.evaluateResidual() == 0;
        const auto* h          = branch.getCouplingResidual().getData();
        success               *= isEqual(bus1.Ir(), ScalarT{3.0} + h[0]);
        success               *= isEqual(bus1.Ii(), ScalarT{4.0} + h[1]);
        success               *= system.evaluateJacobian() == 0;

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

        // Reconnect without changing the state count or the number of bus ports.
        load.getBusPorts().template get<PhasorDynamics::LoadZBuses::bus>().connect(&bus2);
        success               *= system.allocate() == 0;
        success               *= system.initialize() == 0;
        load.y().getData()[0]  = 7.0;
        success               *= system.evaluateResidual() == 0;
        const auto* moved      = branch.getCouplingResidual().getData();
        success               *= isEqual(bus1.Ir(), moved[0]);
        success               *= isEqual(bus2.Ir(), moved[2] + 7.0);
#ifdef GRIDKIT_ENABLE_ENZYME
        success         *= system.evaluateJacobian() == 0;
        const auto jac   = MapFromCsr(system.getCsrJacobian());
        const auto col   = load.getVariableIndex(0);
        success         *= !jac.at(bus1.getResidualIndex(0)).contains(col);
        const auto& row  = jac.at(bus2.getResidualIndex(0));
        success         *= row.contains(col) && isEqual(row.at(col), RealT{1.0});
#endif
        return success.report(__func__);
      }

      TestOutcome subsystemCouplings()
      {
        using namespace GridKit::PhasorDynamics;

        TestStatus success = true;

        Bus<ScalarT, IdxT>   bus_a(1.0, 0.0);
        Bus<ScalarT, IdxT>   bus_b(1.0, 0.0);
        LoadZ<ScalarT, IdxT> load(loadZData(1.0, 1.0));

        SystemModel<ScalarT, IdxT> a;
        SystemModel<ScalarT, IdxT> b;
        SystemModel<ScalarT, IdxT> system;

        a.addBus(&bus_a);
        b.addBus(&bus_b);
        system.addSubsystem(&a);
        system.addSubsystem(&b);

        success *= bus_b.setFault(true, 1.0, 0.0) == 0;
        success *= system.allocate() == 0;

        // Growing A shifts the fault in B to a new pair of rows.
        const IdxT previous_row = bus_b.getResidualIndex(0);
        auto&      port         = load.getBusPorts().template get<LoadZBuses::bus>();
        port.connect(&bus_a);
        a.addComponent(&load);

        success *= system.allocate() == 0;
        success *= bus_b.getResidualIndex(0) == previous_row + load.size();

#ifdef GRIDKIT_ENABLE_ENZYME
        success *= system.evaluateJacobian() == 0;

        const auto jac  = MapFromCsr(system.getCsrJacobian());
        const auto row  = bus_b.getResidualIndex(0);
        const auto col  = bus_b.getVariableIndex(0);
        success        *= jac.at(row).contains(col)
                   && isEqual(jac.at(row).at(col), RealT{-1.0});
#endif

        // A device cannot contribute to a sibling subsystem's bus.
        port.connect(&bus_b);

        const auto previous_verbosity = Log::verbosity();
        Log::setVerbosity(Log::Verbosity::NONE);
        success *= throws<std::runtime_error>([&]()
                                              { system.allocate(); });
        Log::setVerbosity(previous_verbosity);

        return success.report(__func__);
      }

      /// Changing only the input count must rebind the following subsystem.
      TestOutcome inputStorage()
      {
        using namespace GridKit::PhasorDynamics;
        TestStatus success = true;

        StatusComponent first(2), second(1);
        first.w_size_  = 2;
        second.w_size_ = 1;

        SystemModel<ScalarT, IdxT> a, b, system;
        a.addComponent(&first);
        b.addComponent(&second);
        system.addSubsystem(&a);
        system.addSubsystem(&b);

        success *= system.allocate() == 0;
        success *= system.inputSize() == 3;
        success *= second.w_.getData() == first.w_.getData() + 2;
        success *= second.w_indices_.getData() == first.w_indices_.getData() + 2;
        success *= second.h_indices_.getData() == first.h_indices_.getData() + 2;

        // Allocation can evaluate the residual during Jacobian pattern discovery.
        const int calls  = first.residual_calls;
        success         *= system.evaluateResidual() == 0;
        for (auto* device : {&first, &second})
        {
          success *= device->gather_calls == calls + 1;
          success *= device->residual_calls == calls + 1;
          success *= device->scatter_calls == calls + 1;
        }

        first.w_size_  = 4;
        success       *= system.allocate() == 0;
        success       *= system.inputSize() == 5;
        success       *= first.w_.getSize() == 4;
        success       *= second.w_.getData() == first.w_.getData() + 4;
        success       *= second.w_indices_.getData() == first.w_indices_.getData() + 4;
        success       *= second.h_indices_.getData() == first.h_indices_.getData() + 2;

        return success.report(__func__);
      }

      TestOutcome modelVectorsAliasSystemStorage()
      {
        TestStatus success = true;

        PhasorDynamics::SystemModel<ScalarT, IdxT> system;
        PhasorDynamics::Bus<ScalarT, IdxT>         bus1(1.0, 2.0);
        PhasorDynamics::BusInfinite<ScalarT, IdxT> infinite_bus;
        PhasorDynamics::Bus<ScalarT, IdxT>         bus2(3.0, 4.0);
        PhasorDynamics::Branch<ScalarT, IdxT>      branch(branchData(1.0, 0.0, 0.0, 0.0));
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
          success *= model.getVariableIndices().getData() == system.getVariableIndices().getData() + offset;
          success *= model.getResidualIndices().getData() == system.getResidualIndices().getData() + offset;

          checkAlias(system.y(), model.y(), offset);
          checkAlias(system.yp(), model.yp(), offset);
          checkAlias(system.getResidual(), model.getResidual(), offset);
          checkAlias(system.absoluteTolerance(), model.absoluteTolerance(), offset);
        };

        const IdxT bus2_offset = bus1.size();
        const IdxT load_offset = bus1.size() + bus2.size();
        const auto bus2_first  = static_cast<std::size_t>(bus2_offset);

        const auto& external  = system.getCouplingResidual();
        success              *= system.couplingSize() == 6;
        success              *= external.getSize() == system.couplingSize();
        success              *= branch.couplingSize() == 4;
        success              *= load.couplingSize() == 2;
        success              *= branch.getCouplingResidual().getData() == external.getData();
        success              *= load.getCouplingResidual().getData() == external.getData() + 4;

        // Bind the currents in reverse device order, independently of the state offsets.
        typename ComponentT::VectorT empty, w, h;
        success *= infinite_bus.bind(empty, empty, empty, empty, 0) == 0;
        success *= system.inputSize() == 9;
        success *= w.resize(system.inputSize()) == 0;
        success *= h.resize(system.couplingSize()) == 0;
        success *= bus2.bind(system.y(),
                             system.yp(),
                             system.getResidual(),
                             system.absoluteTolerance(),
                             bus2_offset)
                   == 0;
        success *= load.bind(system.y(), system.yp(), w, system.getResidual(), h, system.absoluteTolerance(), load_offset, branch.inputSize(), 0) == 0;
        success *= branch.bind(empty, empty, w, empty, h, empty, 0, 0, load.couplingSize()) == 0;
        success *= load.getCouplingResidual().getData() == h.getData();
        success *= branch.getCouplingResidual().getData() == h.getData() + 2;

        // Reject invalid slices and stale input data before changing any views.
        const auto previous_verbosity = Log::verbosity();
        Log::setVerbosity(Log::Verbosity::NONE);
        for (const IdxT offset : {w.getSize() - 1, std::numeric_limits<IdxT>::max()})
        {
          success *= load.bind(system.y(), system.yp(), w, system.getResidual(), h, system.absoluteTolerance(), 0, offset, 0) != 0;
        }
        for (const IdxT offset : {h.getSize() - 1, std::numeric_limits<IdxT>::max()})
        {
          success *= load.bind(system.y(), system.yp(), w, system.getResidual(), h, system.absoluteTolerance(), 0, 0, offset) != 0;
        }
        typename ComponentT::VectorT stale(load.inputSize());
        success *= load.bind(system.y(), system.yp(), stale, system.getResidual(), h, system.absoluteTolerance(), 0, 0, 2) != 0;
        Log::setVerbosity(previous_verbosity);
        success *= load.y().getData() == system.y().getData() + load_offset;
        success *= load.getCouplingResidual().getData() == h.getData();

        // Each device writes its own input slice, independently of the current order.
        bus1.y().getData()[0] = 1.0;
        bus1.y().getData()[1] = 2.0;
        bus2.y().getData()[0] = 3.0;
        bus2.y().getData()[1] = 4.0;
        system.gather();
        success            *= branch.evaluateResidual() == 0;
        success            *= load.evaluateResidual() == 0;
        const auto* inputs  = w.getData();
        success            *= isEqual(inputs[0], ScalarT{0.0});
        success            *= isEqual(inputs[1], ScalarT{0.0});
        success            *= isEqual(inputs[2], ScalarT{1.0});
        success            *= isEqual(inputs[3], ScalarT{2.0});
        success            *= isEqual(inputs[4], ScalarT{3.0});
        success            *= isEqual(inputs[5], ScalarT{4.0});
        success            *= isEqual(inputs[6], ScalarT{0.0});
        success            *= isEqual(inputs[7], ScalarT{3.0});
        success            *= isEqual(inputs[8], ScalarT{4.0});

        bus2.getResidual().setToConst(1.0);
        load.scatter();
        success *= isEqual(bus2.getResidual().getData()[0], ScalarT{1.0} + load.getCouplingResidual().getData()[0]);
        success *= isEqual(bus2.getResidual().getData()[1], ScalarT{1.0} + load.getCouplingResidual().getData()[1]);

        // Reallocate to restore the system's original coupling order.
        success *= system.allocate() == 0;
        success *= branch.getCouplingResidual().getData() == external.getData();
        success *= load.getCouplingResidual().getData() == external.getData() + 4;

        // Rebinding must leave each bus current counted exactly once.
        success               *= system.initialize() == 0;
        load.y().getData()[0]  = 5.0;
        load.y().getData()[1]  = 9.0;
        success               *= system.evaluateResidual() == 0;
        success               *= isEqual(bus2.Ir(), ScalarT{3.0});
        success               *= isEqual(bus2.Ii(), ScalarT{7.0});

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

      /// Initialization stops at the first error. A failed residual must not scatter.
      TestOutcome componentEvaluation()
      {
        TestStatus                                 success = true;
        StatusComponent                            first, second;
        PhasorDynamics::SystemModel<ScalarT, IdxT> system;
        system.addComponent(&first);
        system.addComponent(&second);
        success *= system.allocate() == 0;

        first.initialization_status   = 1;
        second.initialization_status  = -1;
        success                      *= system.initialize() == 1;

        first.initialization_status  = 0;
        success                     *= system.initialize() == -1;

        second.initialization_status  = 0;
        success                      *= system.initialize() == 0;

        const int calls         = first.scatter_calls;
        second.residual_status  = -2;
        success                *= system.evaluateResidual() == -2;
        success                *= first.scatter_calls == calls;
        success                *= second.scatter_calls == calls;

        second.residual_status  = 0;
        second.fail_residual    = true;
        success                *= throws<std::runtime_error>([&]()
                                              { system.evaluateResidual(); });
        success                *= first.scatter_calls == calls;
        success                *= second.scatter_calls == calls;

        second.fail_residual  = false;
        success              *= system.evaluateResidual() == 0;
        success              *= first.scatter_calls == calls + 1;
        success              *= second.scatter_calls == calls + 1;
        return success.report(__func__);
      }

      /// SystemModel propagates a statically valid component's initialization error.
      TestOutcome componentInitializationError()
      {
        TestStatus success = true;

        PhasorDynamics::SystemModel<ScalarT, IdxT> system;
        StatusComponent                            component;
        component.initialization_status = 1;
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
      TestOutcome sparsePatternErrors()
      {
        TestStatus success = true;

        StatusComponent                            component;
        PhasorDynamics::SystemModel<ScalarT, IdxT> subsystem;
        PhasorDynamics::SystemModel<ScalarT, IdxT> system;

        subsystem.addComponent(&component);
        system.addSubsystem(&subsystem);

        const auto previous_verbosity = Log::verbosity();
        Log::setVerbosity(Log::Verbosity::NONE);

        component.initialization_status  = 1;
        success                         *= throws<std::runtime_error>([&]()
                                              { system.allocate(); });
        success                         *= component.residual_calls == 0;
        success                         *= component.jacobian_calls == 0;

        component.initialization_status  = 0;
        component.fail_residual          = true;
        success                         *= throws<std::runtime_error>([&]()
                                              { system.allocate(); });
        success                         *= component.residual_calls == 1;
        success                         *= component.jacobian_calls == 0;

        component.fail_residual    = false;
        component.jacobian_status  = -3;
        success                   *= throws<std::runtime_error>([&]()
                                              { system.allocate(); });
        success                   *= component.residual_calls == 2;
        success                   *= component.jacobian_calls == 1;

        Log::setVerbosity(previous_verbosity);

        component.jacobian_status  = 0;
        success                   *= system.allocate() == 0;

        component.jacobian_status  = -3;
        success                   *= system.evaluateJacobian() == -3;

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
        auto line = data.add(PhasorDynamics::BRANCH_MANIFEST, "1");

        // Branch 0-1
        line.set(BranchBuses::bus1, data.bus[0].bus_id);
        line.set(BranchBuses::bus2, data.bus[1].bus_id);
        line.set(BranchParameters::R, 2.0);
        line.set(BranchParameters::X, 4.0);
        line.set(BranchParameters::G, 0.2);
        line.set(BranchParameters::B, 1.2);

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
