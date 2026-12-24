#pragma once

#include <GridKit/Model/PhasorDynamics/Branch/BranchData.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/BusData.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REECB/ReecbData.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REPCA/RepcaData.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/REGCA/RegcaData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/IEEET1/Ieeet1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/Tgov1/Tgov1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Load/LoadZ/LoadZData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalSource/ConstantSignalSourceData.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENROU/GenrouData.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENSAL/GensalData.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GenClassical/GenClassicalData.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModel.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModelData.hpp>
#include <GridKit/Model/VariableMonitor.hpp>
#include <GridKit/Solver/Dynamic/Ida.hpp>
#include <GridKit/Testing/TestHelpers.hpp>
#include <GridKit/Testing/Testing.hpp>

namespace GridKit
{
  namespace Testing
  {
    using namespace GridKit::PhasorDynamics;
    using namespace GridKit::Model;

    template <typename real_type, typename index_type>
    class PDIntegrationTests
    {
    public:
      using RealT            = real_type;
      using IdxT             = index_type;
      using BusDataT         = BusData<RealT, IdxT>;
      using SystemModelDataT = SystemModelData<RealT, IdxT>;

      TestStatus compare(const SystemModelDataT& a, const SystemModelDataT& b)
      {
        TestStatus success = true;

        success *= a.bus.size() == b.bus.size();
        for (std::size_t i = 0; i < a.bus.size(); ++i)
        {
          const auto& abus = a.bus[i];
          const auto& bbus = b.bus[i];

          success *= abus.bus_id == bbus.bus_id;
          success *= abus.bus_type == bbus.bus_type;
          success *= abus.initial_values == bbus.initial_values;
        }

        success *= a.signal.size() == b.signal.size();
        for (std::size_t i = 0; i < a.signal.size(); ++i)
        {
          const auto& as = a.signal[i];
          const auto& bs = b.signal[i];

          success *= as.name == bs.name;
          success *= as.signal_id == bs.signal_id;
        }

        success *= a.devices.size() == b.devices.size();
        for (std::size_t i = 0; i < a.devices.size() && i < b.devices.size(); ++i)
        {
          const auto& lhs  = a.devices[i];
          const auto& rhs  = b.devices[i];
          success         *= lhs.device_class == rhs.device_class;
          success         *= lhs.disambiguation_string == rhs.disambiguation_string;
          success         *= lhs.parameters == rhs.parameters;
          success         *= lhs.buses == rhs.buses;
          success         *= lhs.signal_inputs == rhs.signal_inputs;
          success         *= lhs.signal_outputs == rhs.signal_outputs;
        }

        return success;
      }

      std::unique_ptr<ErrorSet> runSimulation(SystemModelDataT&  system_data,
                                              IdxT               fault_bus,
                                              RealT              R,
                                              RealT              X,
                                              const std::string& ref_file)
      {
        // Create system model
        SystemModel<RealT, IdxT> sys(system_data);
        sys.addMonitorSink({.format = VariableMonitorFormat::CSV, .file_name = "mon.csv"});
        sys.allocate();

        // Get access to the faulted bus
        auto* bus = sys.getBus(fault_bus);

        // Set time step to 1/4 of a 60Hz cycle
        real_type dt = 1.0 / 4.0 / 60.0;

        // Set up simulation
        AnalysisManager::Sundials::Ida<RealT, size_t> ida(&sys);
        ida.setTolerance(static_cast<RealT>(1.0e-7),
                         static_cast<RealT>(1.0e-9));
        ida.configureSimulation();

        // Run for 1s
        ida.initializeSimulation(0.0, true);
        ida.runSimulation(1.0, dt);

        // Introduce fault and run for the next 0.1s
        bus->setFault(true, R, X);
        ida.initializeSimulation(1.0);
        ida.runSimulation(1.1, dt);

        // Clear the fault and run until t = 10s.
        bus->clearFault();
        ida.initializeSimulation(1.1);
        ida.runSimulation(10.0, dt);

        sys.stopMonitor();

        // Return error set
        return GridKit::Testing::compareCSV("mon.csv", ref_file);
      }

      TestOutcome twoBusBasic()
      {
        using namespace GridKit::PhasorDynamics;
        using BusType   = BusDataT::BusType;
        using BusVar    = BusMonitorableVariables;
        using GenrouVar = GenrouMonitorableVariables;

        SystemModelDataT set_data;

        set_data.bus.resize(2);
        set_data.bus[0].bus_id   = 0;
        set_data.bus[0].bus_type = BusType::DEFAULT;

        set_data.bus[0].initial_values[BusInitialValues::Vr] = 0.99498743710662;
        set_data.bus[0].initial_values[BusInitialValues::Vi] = 0.1;
        set_data.bus[0].monitored_variables.insert(BusVar::Vm);

        set_data.bus[1].bus_id   = 1;
        set_data.bus[1].bus_type = BusType::SLACK;

        set_data.bus[1].initial_values[BusInitialValues::Vr] = 1.0;
        set_data.bus[1].initial_values[BusInitialValues::Vi] = 0.0;

        auto branch = set_data.add(BRANCH_MANIFEST, "BR1");
        branch.set(BranchBuses::bus1, set_data.bus[0].bus_id);
        branch.set(BranchBuses::bus2, set_data.bus[1].bus_id);
        branch.set(BranchParameters::R, 0.0);
        branch.set(BranchParameters::X, 0.1);
        branch.set(BranchParameters::G, 0.0);
        branch.set(BranchParameters::B, 0.0);

        auto machine = set_data.add(GENROU_MANIFEST, "DV1");
        machine.set(GenrouBuses::bus, 0);
        machine.set(GenrouParameters::H, 3.);
        machine.set(GenrouParameters::D, 0.);
        machine.set(GenrouParameters::Ra, 0.);
        machine.set(GenrouParameters::Tdop, 7.);
        machine.set(GenrouParameters::Tdopp, .04);
        machine.set(GenrouParameters::Tqopp, .05);
        machine.set(GenrouParameters::Tqop, .75);
        machine.set(GenrouParameters::Xd, 2.1);
        machine.set(GenrouParameters::Xdp, 0.2);
        machine.set(GenrouParameters::Xdpp, 0.18);
        machine.set(GenrouParameters::Xq, 0.5);
        machine.set(GenrouParameters::Xqp, 0.5);
        machine.set(GenrouParameters::Xqpp, 0.18);
        machine.set(GenrouParameters::Xl, 0.15);
        machine.set(GenrouParameters::S10, 0.);
        machine.set(GenrouParameters::S12, 0.);
        machine.monitor(GenrouVar::speed);

        // Terminal current of 1 + j0.05013 p.u. at bus 0
        machine.set(GenrouInitialValues::ir, 1.0);
        machine.set(GenrouInitialValues::ii, 0.05012562893380035);
        machine.set(GenrouInitialValues::pmech, 1.0);
        machine.set(GenrouInitialValues::efd, 1.9140319990757353);

        std::string      in_file   = "TwoBusBasic/TwoBusBasic.case.json";
        SystemModelDataT file_data = parseSystemModelData(in_file);
        applyState("TwoBusBasic/TwoBusBasic.state.json", file_data);

        auto success = compare(set_data, file_data);

        auto error_set = runSimulation(set_data, 0, 0.0, 1e-3, "TwoBusBasic/reference/TwoBusBasic.ref.csv");

        RealT error_V_allowed = 2.01e-4;
        RealT error_w_allowed = 1e-4;

        success *= error_set->var_errors[0].max_value < error_V_allowed;
        success *= error_set->var_errors[1].max_value < error_w_allowed;

        return success.report(__func__);
      }

      TestOutcome twoBusIeeet1()
      {
        using namespace GridKit::PhasorDynamics;
        using namespace GridKit::PhasorDynamics::Governor;
        using namespace GridKit::PhasorDynamics::Exciter;
        using BusType   = BusDataT::BusType;
        using BusVar    = BusMonitorableVariables;
        using GenrouVar = GenrouMonitorableVariables;
        using Ieeet1Var = Ieeet1MonitorableVariables;

        SystemModelDataT set_data;

        set_data.bus.resize(2);
        set_data.bus[0].bus_id   = 0;
        set_data.bus[0].bus_type = BusType::DEFAULT;

        set_data.bus[0].initial_values[BusInitialValues::Vr] = 0.99498743710662;
        set_data.bus[0].initial_values[BusInitialValues::Vi] = 0.1;
        set_data.bus[0].monitored_variables.insert(BusVar::Vm);
        set_data.bus[1].bus_id   = 1;
        set_data.bus[1].bus_type = BusType::SLACK;

        set_data.bus[1].initial_values[BusInitialValues::Vr] = 1.0;
        set_data.bus[1].initial_values[BusInitialValues::Vi] = 0.0;

        set_data.signal.resize(3);
        set_data.signal[0].name      = "Machine Speed Deviation";
        set_data.signal[0].signal_id = 0;
        set_data.signal[1].name      = "Mechanical Power";
        set_data.signal[1].signal_id = 1;
        set_data.signal[2].name      = "Excitation Field";
        set_data.signal[2].signal_id = 2;

        auto branch = set_data.add(BRANCH_MANIFEST, "BR1");
        branch.set(BranchBuses::bus1, set_data.bus[0].bus_id);
        branch.set(BranchBuses::bus2, set_data.bus[1].bus_id);
        branch.set(BranchParameters::R, 0.0);
        branch.set(BranchParameters::X, 0.1);
        branch.set(BranchParameters::G, 0.0);
        branch.set(BranchParameters::B, 0.0);

        auto machine = set_data.add(GENROU_MANIFEST, "DV1");
        machine.set(GenrouBuses::bus, 0);
        machine.set(GenrouSignalOutputs::speed, 0);
        machine.set(GenrouSignalInputs::pmech, 1);
        machine.set(GenrouSignalInputs::efd, 2);
        machine.set(GenrouParameters::H, 3.);
        machine.set(GenrouParameters::D, 0.);
        machine.set(GenrouParameters::Ra, 0.);
        machine.set(GenrouParameters::Tdop, 7.);
        machine.set(GenrouParameters::Tdopp, .04);
        machine.set(GenrouParameters::Tqopp, .05);
        machine.set(GenrouParameters::Tqop, .75);
        machine.set(GenrouParameters::Xd, 2.1);
        machine.set(GenrouParameters::Xdp, 0.2);
        machine.set(GenrouParameters::Xdpp, 0.18);
        machine.set(GenrouParameters::Xq, 0.5);
        machine.set(GenrouParameters::Xqp, 0.5);
        machine.set(GenrouParameters::Xqpp, 0.18);
        machine.set(GenrouParameters::Xl, 0.15);
        machine.set(GenrouParameters::S10, 0.);
        machine.set(GenrouParameters::S12, 0.);
        machine.set(GenrouParameters::mva, 100.0);
        machine.monitor(GenrouVar::speed);

        auto tgov1 = set_data.add(Governor::TGOV1_MANIFEST, "DV2");
        tgov1.set(Tgov1SignalInputs::speed, 0);
        tgov1.set(Tgov1SignalOutputs::pmech, 1);
        tgov1.set(Tgov1Parameters::Trate, 100.0);
        tgov1.set(Tgov1Parameters::R, 0.05);
        tgov1.set(Tgov1Parameters::Pvmin, 0.0);
        tgov1.set(Tgov1Parameters::Pvmax, 1.0);
        tgov1.set(Tgov1Parameters::T1, 0.5);
        tgov1.set(Tgov1Parameters::T2, 2.5);
        tgov1.set(Tgov1Parameters::T3, 7.5);
        tgov1.set(Tgov1Parameters::Dt, 0.0);

        auto ieeet1 = set_data.add(Exciter::IEEET1_MANIFEST, "DV3");
        ieeet1.set(Ieeet1Buses::bus, 0);
        ieeet1.set(Ieeet1SignalInputs::speed, 0);
        ieeet1.set(Ieeet1SignalOutputs::efd, 2);
        ieeet1.set(Ieeet1Parameters::Tr, 0.0);
        ieeet1.set(Ieeet1Parameters::Ka, 50.);
        ieeet1.set(Ieeet1Parameters::Ta, 0.04);
        ieeet1.set(Ieeet1Parameters::Ke, -0.06);
        ieeet1.set(Ieeet1Parameters::Te, 0.6);
        ieeet1.set(Ieeet1Parameters::Kf, 0.09);
        ieeet1.set(Ieeet1Parameters::Tf, 1.46);
        ieeet1.set(Ieeet1Parameters::Vrmin, -1.);
        ieeet1.set(Ieeet1Parameters::Vrmax, 1.);
        ieeet1.set(Ieeet1Parameters::E1, 2.8);
        ieeet1.set(Ieeet1Parameters::E2, 3.373);
        ieeet1.set(Ieeet1Parameters::Se1, 0.04);
        ieeet1.set(Ieeet1Parameters::Se2, 0.33);
        ieeet1.set(Ieeet1Parameters::Ispdlim, 0.);
        ieeet1.monitor(Ieeet1Var::efd);

        std::string      in_file   = "TwoBusIeeet1/TwoBusIeeet1.case.json";
        SystemModelDataT file_data = parseSystemModelData(in_file);
        applyState("TwoBusIeeet1/TwoBusIeeet1.state.json", file_data);

        auto success = compare(set_data, file_data);

        return success.report(__func__);
      }

      TestOutcome twoBusTgov1()
      {
        using namespace GridKit::PhasorDynamics;
        using namespace GridKit::PhasorDynamics::Governor;
        using BusType   = BusDataT::BusType;
        using BusVar    = BusMonitorableVariables;
        using GenrouVar = GenrouMonitorableVariables;

        SystemModelDataT set_data;

        set_data.bus.resize(2);
        set_data.bus[0].bus_id   = 0;
        set_data.bus[0].bus_type = BusType::DEFAULT;

        set_data.bus[0].initial_values[BusInitialValues::Vr] = 0.99498743710662;
        set_data.bus[0].initial_values[BusInitialValues::Vi] = 0.1;
        set_data.bus[0].monitored_variables.insert(BusVar::Vm);
        set_data.bus[1].bus_id   = 1;
        set_data.bus[1].bus_type = BusType::SLACK;

        set_data.bus[1].initial_values[BusInitialValues::Vr] = 1.0;
        set_data.bus[1].initial_values[BusInitialValues::Vi] = 0.0;

        set_data.signal.resize(2);
        set_data.signal[0].name      = "Machine Speed Deviation";
        set_data.signal[0].signal_id = 0;
        set_data.signal[1].name      = "Mechanical Power";
        set_data.signal[1].signal_id = 1;

        auto branch = set_data.add(BRANCH_MANIFEST, "BR1");
        branch.set(BranchBuses::bus1, set_data.bus[0].bus_id);
        branch.set(BranchBuses::bus2, set_data.bus[1].bus_id);
        branch.set(BranchParameters::R, 0.0);
        branch.set(BranchParameters::X, 0.1);
        branch.set(BranchParameters::G, 0.0);
        branch.set(BranchParameters::B, 0.0);

        auto machine = set_data.add(GENROU_MANIFEST, "DV1");
        machine.set(GenrouBuses::bus, 0);
        machine.set(GenrouSignalOutputs::speed, 0);
        machine.set(GenrouSignalInputs::pmech, 1);
        machine.set(GenrouParameters::H, 3.);
        machine.set(GenrouParameters::D, 0.);
        machine.set(GenrouParameters::Ra, 0.);
        machine.set(GenrouParameters::Tdop, 7.);
        machine.set(GenrouParameters::Tdopp, .04);
        machine.set(GenrouParameters::Tqopp, .05);
        machine.set(GenrouParameters::Tqop, .75);
        machine.set(GenrouParameters::Xd, 2.1);
        machine.set(GenrouParameters::Xdp, 0.2);
        machine.set(GenrouParameters::Xdpp, 0.18);
        machine.set(GenrouParameters::Xq, 0.5);
        machine.set(GenrouParameters::Xqp, 0.5);
        machine.set(GenrouParameters::Xqpp, 0.18);
        machine.set(GenrouParameters::Xl, 0.15);
        machine.set(GenrouParameters::S10, 0.);
        machine.set(GenrouParameters::S12, 0.);
        machine.set(GenrouParameters::mva, 100.0);
        machine.monitor(GenrouVar::speed);

        auto tgov1 = set_data.add(Governor::TGOV1_MANIFEST, "DV2");
        tgov1.set(Tgov1SignalInputs::speed, 0);
        tgov1.set(Tgov1SignalOutputs::pmech, 1);
        tgov1.set(Tgov1Parameters::Trate, 100.0);
        tgov1.set(Tgov1Parameters::R, 0.05);
        tgov1.set(Tgov1Parameters::Pvmin, 0.0);
        tgov1.set(Tgov1Parameters::Pvmax, 1.0);
        tgov1.set(Tgov1Parameters::T1, 0.5);
        tgov1.set(Tgov1Parameters::T2, 2.5);
        tgov1.set(Tgov1Parameters::T3, 7.5);
        tgov1.set(Tgov1Parameters::Dt, 0.0);

        std::string      in_file   = "TwoBusTgov1/TwoBusTgov1.case.json";
        SystemModelDataT file_data = parseSystemModelData(in_file);
        applyState("TwoBusTgov1/TwoBusTgov1.state.json", file_data);

        auto success = compare(set_data, file_data);
        return success.report(__func__);
      }

      TestOutcome threeBusBasic()
      {
        using namespace GridKit::PhasorDynamics;
        using BusType   = BusDataT::BusType;
        using BusVar    = BusMonitorableVariables;
        using GenrouVar = GenrouMonitorableVariables;

        SystemModelDataT set_data;

        set_data.bus.resize(3);
        set_data.bus[0].bus_id   = 0;
        set_data.bus[0].bus_type = BusType::SLACK;

        set_data.bus[0].initial_values[BusInitialValues::Vr] = 1.06;
        set_data.bus[0].initial_values[BusInitialValues::Vi] = 0.0;
        set_data.bus[0].monitored_variables.insert(BusVar::Vm);
        set_data.bus[1].bus_id   = 1;
        set_data.bus[1].bus_type = BusType::DEFAULT;

        set_data.bus[1].initial_values[BusInitialValues::Vr] = 1.0599554903304942;
        set_data.bus[1].initial_values[BusInitialValues::Vi] = -0.009713831285438504;
        set_data.bus[1].monitored_variables.insert(BusVar::Vm);
        set_data.bus[2].bus_id   = 2;
        set_data.bus[2].bus_type = BusType::DEFAULT;

        set_data.bus[2].initial_values[BusInitialValues::Vr] = 0.9610819780772559;
        set_data.bus[2].initial_values[BusInitialValues::Vi] = -0.13123045155416033;
        set_data.bus[2].monitored_variables.insert(BusVar::Vm);

        auto branch1 = set_data.add(BRANCH_MANIFEST, "BR_0_1");
        branch1.set(BranchBuses::bus1, set_data.bus[0].bus_id);
        branch1.set(BranchBuses::bus2, set_data.bus[1].bus_id);
        branch1.set(BranchParameters::R, 0.05);
        branch1.set(BranchParameters::X, 0.21);
        branch1.set(BranchParameters::G, 0.0);
        branch1.set(BranchParameters::B, 0.1);

        auto branch2 = set_data.add(BRANCH_MANIFEST, "BR_0_2");
        branch2.set(BranchBuses::bus1, set_data.bus[0].bus_id);
        branch2.set(BranchBuses::bus2, set_data.bus[2].bus_id);
        branch2.set(BranchParameters::R, 0.06);
        branch2.set(BranchParameters::X, 0.15);
        branch2.set(BranchParameters::G, 0.);
        branch2.set(BranchParameters::B, 0.12);

        auto branch3 = set_data.add(BRANCH_MANIFEST, "BR_1_2");
        branch3.set(BranchBuses::bus1, set_data.bus[1].bus_id);
        branch3.set(BranchBuses::bus2, set_data.bus[2].bus_id);
        branch3.set(BranchParameters::R, 0.08);
        branch3.set(BranchParameters::X, 0.27);
        branch3.set(BranchParameters::G, 0.);
        branch3.set(BranchParameters::B, 0.45);

        auto load = set_data.add(LOADZ_MANIFEST, "load_2_0");
        load.set(LoadZBuses::bus, 2);
        load.set(LoadZParameters::R, 0.4447197839297772);
        load.set(LoadZParameters::X, 0.20330047265361242);

        auto machine1 = set_data.add(GENROU_MANIFEST, "genrou_2_1");
        machine1.set(GenrouBuses::bus, 1);
        machine1.set(GenrouParameters::H, 2.7);
        machine1.set(GenrouParameters::D, 0.);
        machine1.set(GenrouParameters::Ra, 0.);
        machine1.set(GenrouParameters::Tdop, 7.);
        machine1.set(GenrouParameters::Tdopp, .04);
        machine1.set(GenrouParameters::Tqopp, .05);
        machine1.set(GenrouParameters::Tqop, .75);
        machine1.set(GenrouParameters::Xd, 1.9);
        machine1.set(GenrouParameters::Xdp, 0.17);
        machine1.set(GenrouParameters::Xdpp, 0.15);
        machine1.set(GenrouParameters::Xq, 0.4);
        machine1.set(GenrouParameters::Xqp, 0.35);
        machine1.set(GenrouParameters::Xqpp, 0.15);
        machine1.set(GenrouParameters::Xl, 0.14999);
        machine1.set(GenrouParameters::S10, 0.);
        machine1.set(GenrouParameters::S12, 0.);
        machine1.monitor(GenrouVar::speed);

        auto machine2 = set_data.add(GENROU_MANIFEST, "genrou_3_1");
        machine2.set(GenrouBuses::bus, 2);
        machine2.set(GenrouParameters::H, 1.6);
        machine2.set(GenrouParameters::D, 0.);
        machine2.set(GenrouParameters::Ra, 0.);
        machine2.set(GenrouParameters::Tdop, 7.5);
        machine2.set(GenrouParameters::Tdopp, .04);
        machine2.set(GenrouParameters::Tqopp, .05);
        machine2.set(GenrouParameters::Tqop, .75);
        machine2.set(GenrouParameters::Xd, 2.3);
        machine2.set(GenrouParameters::Xdp, 0.2);
        machine2.set(GenrouParameters::Xdpp, 0.18);
        machine2.set(GenrouParameters::Xq, 0.5);
        machine2.set(GenrouParameters::Xqp, 0.5);
        machine2.set(GenrouParameters::Xqpp, 0.18);
        machine2.set(GenrouParameters::Xl, 0.15);
        machine2.set(GenrouParameters::S10, 0.);
        machine2.set(GenrouParameters::S12, 0.);
        machine2.monitor(GenrouVar::speed);

        std::string      in_file   = "ThreeBusBasic/ThreeBusBasic.case.json";
        SystemModelDataT file_data = parseSystemModelData(in_file);
        applyState("ThreeBusBasic/ThreeBusBasic.state.json", file_data);

        auto success = compare(set_data, file_data);
        return success.report(__func__);
      }

      TestOutcome threeBusClassical()
      {
        using namespace GridKit::PhasorDynamics;
        using BusType = BusDataT::BusType;
        using BusVar  = BusMonitorableVariables;
        using GenVar  = GenClassicalMonitorableVariables;

        SystemModelDataT set_data;

        set_data.bus.resize(3);
        set_data.bus[0].bus_id   = 0;
        set_data.bus[0].bus_type = BusType::SLACK;

        set_data.bus[0].initial_values[BusInitialValues::Vr] = 1.06;
        set_data.bus[0].initial_values[BusInitialValues::Vi] = 0.0;

        set_data.bus[1].bus_id   = 1;
        set_data.bus[1].bus_type = BusType::DEFAULT;

        set_data.bus[1].initial_values[BusInitialValues::Vr] = 1.0599554903304942;
        set_data.bus[1].initial_values[BusInitialValues::Vi] = -0.009713831285438504;
        set_data.bus[1].monitored_variables.insert(BusVar::Vm);
        set_data.bus[2].bus_id   = 2;
        set_data.bus[2].bus_type = BusType::DEFAULT;

        set_data.bus[2].initial_values[BusInitialValues::Vr] = 0.9610819780772559;
        set_data.bus[2].initial_values[BusInitialValues::Vi] = -0.13123045155416033;
        set_data.bus[2].monitored_variables.insert(BusVar::Vm);

        auto branch1 = set_data.add(BRANCH_MANIFEST, "BR_1_2");
        branch1.set(BranchBuses::bus1, set_data.bus[0].bus_id);
        branch1.set(BranchBuses::bus2, set_data.bus[1].bus_id);
        branch1.set(BranchParameters::R, 0.05);
        branch1.set(BranchParameters::X, 0.21);
        branch1.set(BranchParameters::G, 0.0);
        branch1.set(BranchParameters::B, 0.1);

        auto branch2 = set_data.add(BRANCH_MANIFEST, "BR_1_3");
        branch2.set(BranchBuses::bus1, set_data.bus[0].bus_id);
        branch2.set(BranchBuses::bus2, set_data.bus[2].bus_id);
        branch2.set(BranchParameters::R, 0.06);
        branch2.set(BranchParameters::X, 0.15);
        branch2.set(BranchParameters::G, 0.);
        branch2.set(BranchParameters::B, 0.12);

        auto branch3 = set_data.add(BRANCH_MANIFEST, "BR_2_3");
        branch3.set(BranchBuses::bus1, set_data.bus[1].bus_id);
        branch3.set(BranchBuses::bus2, set_data.bus[2].bus_id);
        branch3.set(BranchParameters::R, 0.08);
        branch3.set(BranchParameters::X, 0.27);
        branch3.set(BranchParameters::G, 0.);
        branch3.set(BranchParameters::B, 0.45);

        auto load = set_data.add(LOADZ_MANIFEST, "load_3_1");
        load.set(LoadZBuses::bus, 2);
        load.set(LoadZParameters::R, 0.4447197839297772);
        load.set(LoadZParameters::X, 0.20330047265361242);

        auto machine1 = set_data.add(GENCLASSICAL_MANIFEST, "genrou_2_1");
        machine1.set(GenClassicalBuses::bus, set_data.bus[1].bus_id);
        machine1.set(GenClassicalParameters::H, 2.7);
        machine1.set(GenClassicalParameters::D, 0.);
        machine1.set(GenClassicalParameters::Ra, 0.);
        machine1.set(GenClassicalParameters::Xdp, 0.17);
        machine1.monitor(GenVar::speed);

        auto machine2 = set_data.add(GENCLASSICAL_MANIFEST, "genrou_3_1");
        machine2.set(GenClassicalBuses::bus, set_data.bus[2].bus_id);
        machine2.set(GenClassicalParameters::H, 1.6);
        machine2.set(GenClassicalParameters::D, 0.);
        machine2.set(GenClassicalParameters::Ra, 0.);
        machine2.set(GenClassicalParameters::Xdp, 0.2);
        machine2.monitor(GenVar::speed);

        std::string      in_file   = "ThreeBusClassical/ThreeBusClassical.case.json";
        SystemModelDataT file_data = parseSystemModelData(in_file);
        applyState("ThreeBusClassical/ThreeBusClassical.state.json", file_data);

        auto success = compare(set_data, file_data);
        return success.report(__func__);
      }

      /// A finite plant-reference pulse propagates through the public REPCA,
      /// REECB, and REGCA signals before the closed loop returns to equilibrium.
      TestOutcome regcaReecbRepca()
      {
        using namespace GridKit::PhasorDynamics::Controller;
        using namespace GridKit::PhasorDynamics::Converter;

        // Signal IDs are local graph keys. Their enum values only provide a
        // compact set of unique identifiers; the numbers carry no model meaning.
        enum class LoopSignal : size_t
        {
          IPCMD,
          IQCMD,
          IR,
          II,
          PBRANCH,
          QBRANCH,
          QEXT,
          PEXT,
          PLANT_PREF,
        };
        const auto signalId = [](LoopSignal signal)
        {
          return static_cast<IdxT>(signal);
        };

        constexpr IdxT  RENEWABLE_BUS_ID       = static_cast<IdxT>(0);
        constexpr RealT SYSTEM_MVA             = static_cast<RealT>(100.0);
        // The 2:1 base ratio exercises each controller power-base conversion.
        constexpr RealT COMPONENT_MVA          = SYSTEM_MVA / static_cast<RealT>(2.0);
        // A nonzero interior operating point stays clear of controller limits.
        constexpr RealT INITIAL_ACTIVE_POWER   = static_cast<RealT>(0.4);
        constexpr RealT INITIAL_REACTIVE_POWER = static_cast<RealT>(0.05);
        constexpr RealT FAST_TIME_CONSTANT     = static_cast<RealT>(0.02);
        constexpr RealT PLANT_TIME_CONSTANT    = static_cast<RealT>(0.5);
        constexpr RealT REFERENCE_PULSE        = static_cast<RealT>(0.05);
        // Five fast time constants let the perturbation propagate through the
        // converter and electrical controller. One fifth of the pulse proves a
        // material response without pinning an exact transient trajectory.
        constexpr RealT PULSE_DURATION         = static_cast<RealT>(5.0) * FAST_TIME_CONSTANT;
        constexpr RealT MINIMUM_RESPONSE       = REFERENCE_PULSE / static_cast<RealT>(5.0);
        // Preserve the conservative fifty-plant-time-constant recovery window.
        constexpr RealT RECOVERY_HORIZON       = static_cast<RealT>(50.0) * PLANT_TIME_CONSTANT;
        // This is an output cadence; IDA still selects its internal steps.
        constexpr RealT OUTPUT_INTERVAL        = ONE<RealT> / static_cast<RealT>(60.0);
        constexpr RealT RECOVERY_TOLERANCE     = static_cast<RealT>(1.0e-6);

        TestStatus success = true;

        SystemModelDataT data;
        data.va_base = SYSTEM_MVA * static_cast<RealT>(1.0e6);

        auto& bus    = data.bus.emplace_back();
        bus.bus_id   = RENEWABLE_BUS_ID;
        bus.bus_type = BusDataT::BusType::SLACK;

        bus.initial_values[BusInitialValues::Vr] = ONE<RealT>;
        bus.initial_values[BusInitialValues::Vi] = ZERO<RealT>;

        data.signal = {{"Active Current Command", signalId(LoopSignal::IPCMD)},
                       {"Reactive Current Command", signalId(LoopSignal::IQCMD)},
                       {"Branch Current Real", signalId(LoopSignal::IR)},
                       {"Branch Current Imaginary", signalId(LoopSignal::II)},
                       {"Branch Active Power", signalId(LoopSignal::PBRANCH)},
                       {"Branch Reactive Power", signalId(LoopSignal::QBRANCH)},
                       {"Reactive Power Command", signalId(LoopSignal::QEXT)},
                       {"Active Power Command", signalId(LoopSignal::PEXT)},
                       {"Plant Active Power Reference", signalId(LoopSignal::PLANT_PREF)}};

        auto converter = data.add(PhasorDynamics::Converter::REGCA_MANIFEST, "converter");
        converter.set(RegcaBuses::bus, RENEWABLE_BUS_ID);
        converter.set(RegcaSignalInputs::ipcmd, signalId(LoopSignal::IPCMD));
        converter.set(RegcaSignalInputs::iqcmd, signalId(LoopSignal::IQCMD));
        converter.set(RegcaSignalOutputs::ir, signalId(LoopSignal::IR));
        converter.set(RegcaSignalOutputs::ii, signalId(LoopSignal::II));
        converter.set(RegcaSignalOutputs::pbranch, signalId(LoopSignal::PBRANCH));
        converter.set(RegcaSignalOutputs::qbranch, signalId(LoopSignal::QBRANCH));
        converter.set(RegcaParameters::mva, COMPONENT_MVA);
        converter.set(RegcaParameters::Tg, FAST_TIME_CONSTANT);
        converter.set(RegcaParameters::TM, FAST_TIME_CONSTANT);
        converter.set(RegcaParameters::Rqmax, static_cast<RealT>(999.0));
        converter.set(RegcaParameters::Rqmin, static_cast<RealT>(-999.0));
        converter.set(RegcaParameters::Rpmax, static_cast<RealT>(999.0));
        converter.set(RegcaParameters::sL, true);
        converter.set(RegcaParameters::IL1, static_cast<RealT>(1.1));
        converter.set(RegcaParameters::VL0, static_cast<RealT>(0.4));
        converter.set(RegcaParameters::VL1, static_cast<RealT>(0.9));
        converter.set(RegcaParameters::VA0, static_cast<RealT>(0.4));
        converter.set(RegcaParameters::VA1, static_cast<RealT>(0.9));
        converter.set(RegcaParameters::Vhvmax, static_cast<RealT>(1.2));

        // The bus is at 1 + j0, where the terminal current is P - jQ.
        converter.set(RegcaInitialValues::ir, INITIAL_ACTIVE_POWER);
        converter.set(RegcaInitialValues::ii, -INITIAL_REACTIVE_POWER);

        converter.set(RegcaInitialValues::ipcmd, INITIAL_ACTIVE_POWER);
        converter.set(RegcaInitialValues::iqcmd, INITIAL_REACTIVE_POWER);

        auto controller = data.add(PhasorDynamics::Controller::REECB_MANIFEST, "controller");
        controller.set(ReecbBuses::bus, RENEWABLE_BUS_ID);
        controller.set(ReecbSignalInputs::pe, signalId(LoopSignal::PBRANCH));
        controller.set(ReecbSignalInputs::qgen, signalId(LoopSignal::QBRANCH));
        controller.set(ReecbSignalInputs::qext, signalId(LoopSignal::QEXT));
        controller.set(ReecbSignalInputs::pref, signalId(LoopSignal::PEXT));
        controller.set(ReecbSignalOutputs::ipcmd, signalId(LoopSignal::IPCMD));
        controller.set(ReecbSignalOutputs::iqcmd, signalId(LoopSignal::IQCMD));
        controller.set(ReecbParameters::mva, COMPONENT_MVA);
        controller.set(ReecbParameters::Trv, FAST_TIME_CONSTANT);
        controller.set(ReecbParameters::Tp, FAST_TIME_CONSTANT);
        controller.set(ReecbParameters::Kvi, static_cast<RealT>(5.0));
        controller.set(ReecbParameters::QFlag, true);
        controller.set(ReecbParameters::VFlag, true);

        controller.set(ReecbInitialValues::ipcmd, INITIAL_ACTIVE_POWER);
        controller.set(ReecbInitialValues::iqcmd, INITIAL_REACTIVE_POWER);
        controller.set(ReecbInitialValues::pe, INITIAL_ACTIVE_POWER);
        controller.set(ReecbInitialValues::qgen, INITIAL_REACTIVE_POWER);
        controller.set(ReecbInitialValues::qext, INITIAL_REACTIVE_POWER);
        controller.set(ReecbInitialValues::pref, INITIAL_ACTIVE_POWER);

        auto plant = data.add(PhasorDynamics::Controller::REPCA_MANIFEST, "plant");
        plant.set(RepcaBuses::bus, RENEWABLE_BUS_ID);
        plant.set(RepcaSignalInputs::ir, signalId(LoopSignal::IR));
        plant.set(RepcaSignalInputs::ii, signalId(LoopSignal::II));
        plant.set(RepcaSignalInputs::p, signalId(LoopSignal::PBRANCH));
        plant.set(RepcaSignalInputs::q, signalId(LoopSignal::QBRANCH));
        plant.set(RepcaSignalInputs::pref, signalId(LoopSignal::PLANT_PREF));
        plant.set(RepcaSignalOutputs::qext, signalId(LoopSignal::QEXT));
        plant.set(RepcaSignalOutputs::pext, signalId(LoopSignal::PEXT));
        plant.set(RepcaParameters::mva, COMPONENT_MVA);
        plant.set(RepcaParameters::Freqflag, true);
        plant.set(RepcaParameters::Ddn, ZERO<RealT>);
        plant.set(RepcaParameters::Dup, ZERO<RealT>);
        plant.set(RepcaParameters::Tp, FAST_TIME_CONSTANT);
        plant.set(RepcaParameters::Tlag, PLANT_TIME_CONSTANT);

        plant.set(RepcaInitialValues::ir, INITIAL_ACTIVE_POWER);
        plant.set(RepcaInitialValues::ii, -INITIAL_REACTIVE_POWER);
        plant.set(RepcaInitialValues::p, INITIAL_ACTIVE_POWER);
        plant.set(RepcaInitialValues::q, INITIAL_REACTIVE_POWER);
        plant.set(RepcaInitialValues::qext, INITIAL_REACTIVE_POWER);
        plant.set(RepcaInitialValues::pext, INITIAL_ACTIVE_POWER);
        plant.set(RepcaInitialValues::vref, ONE<RealT>);
        plant.set(RepcaInitialValues::pref, INITIAL_ACTIVE_POWER);

        auto reference = data.add(PhasorDynamics::CONSTANT_SIGNAL_SOURCE_MANIFEST, "reference");
        reference.set(ConstantSignalSourceParameters::Sr, INITIAL_ACTIVE_POWER);
        reference.set(ConstantSignalSourceSignalOutputs::sr, signalId(LoopSignal::PLANT_PREF));

        SystemModel<RealT, IdxT> system(data);
        success *= system.allocate() == 0;

        auto* pref_signal    = system.getSignalConnector(signalId(LoopSignal::PLANT_PREF));
        auto* pext_signal    = system.getSignalConnector(signalId(LoopSignal::PEXT));
        auto* qext_signal    = system.getSignalConnector(signalId(LoopSignal::QEXT));
        auto* ipcmd_signal   = system.getSignalConnector(signalId(LoopSignal::IPCMD));
        auto* pbranch_signal = system.getSignalConnector(signalId(LoopSignal::PBRANCH));
        if (pref_signal == nullptr || pext_signal == nullptr || qext_signal == nullptr
            || ipcmd_signal == nullptr || pbranch_signal == nullptr)
        {
          std::cout << "Renewable-control loop is missing a required signal\n";
          success = false;
          return success.report(__func__);
        }

        AnalysisManager::Sundials::Ida<RealT, IdxT> ida(&system);
        success *= ida.configureSimulation() == 0;
        success *= ida.initializeSimulation(ZERO<RealT>) == 0;

        const auto*              equilibrium_values = system.y().getData();
        const std::vector<RealT> equilibrium(
            equilibrium_values,
            equilibrium_values + static_cast<size_t>(system.y().getSize()));

        success *= isEqual(static_cast<RealT>(pref_signal->read()),
                           INITIAL_ACTIVE_POWER,
                           RECOVERY_TOLERANCE);
        success *= isEqual(static_cast<RealT>(pext_signal->read()),
                           INITIAL_ACTIVE_POWER,
                           RECOVERY_TOLERANCE);
        success *= isEqual(static_cast<RealT>(qext_signal->read()),
                           INITIAL_REACTIVE_POWER,
                           RECOVERY_TOLERANCE);

        const RealT pref0    = static_cast<RealT>(pref_signal->read());
        const RealT pext0    = static_cast<RealT>(pext_signal->read());
        const RealT ipcmd0   = static_cast<RealT>(ipcmd_signal->read());
        const RealT pbranch0 = static_cast<RealT>(pbranch_signal->read());

        pref_signal->init(pref0 + REFERENCE_PULSE);
        success *= ida.initializeSimulation(ZERO<RealT>) == 0;
        success *= ida.runSimulation(PULSE_DURATION, OUTPUT_INTERVAL) == 0;

        struct SignalResponse
        {
          const char* label;
          RealT       value;
        };

        const std::array<SignalResponse, 3> responses{{
            {"REPCA PEXT", static_cast<RealT>(pext_signal->read()) - pext0},
            {"REECB IPCMD", static_cast<RealT>(ipcmd_signal->read()) - ipcmd0},
            {"REGCA PBRANCH", static_cast<RealT>(pbranch_signal->read()) - pbranch0},
        }};
        for (const auto& response : responses)
        {
          if (response.value <= MINIMUM_RESPONSE)
          {
            std::cout << response.label << " responded by only " << response.value
                      << " during the reference pulse\n";
            success = false;
          }
        }

        pref_signal->init(pref0);
        success *= ida.initializeSimulation(PULSE_DURATION) == 0;
        success *= ida.runSimulation(PULSE_DURATION + RECOVERY_HORIZON,
                                     OUTPUT_INTERVAL)
                   == 0;

        const auto* final_values = system.y().getData();
        for (size_t entry = 0; entry < equilibrium.size(); ++entry)
        {
          const RealT deviation = final_values[entry] - equilibrium[entry];
          if (!isEqual(deviation, ZERO<RealT>, RECOVERY_TOLERANCE))
          {
            std::cout << "State " << entry << " remains " << deviation
                      << " from its equilibrium after recovery\n";
            success = false;
          }
        }

        return success.report(__func__);
      }
    };
  } // namespace Testing
} // namespace GridKit
