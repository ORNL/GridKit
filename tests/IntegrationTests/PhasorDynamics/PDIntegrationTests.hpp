#pragma once

#include <algorithm>
#include <vector>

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

      /// Append `devices` of the manifest's class to `data`
      template <class Manifest, class Data>
      static void add(SystemModelDataT& data, const Manifest& manifest, const std::vector<Data>& devices)
      {
        for (const auto& device : devices)
        {
          data.devices.push_back(deviceData(manifest, device));
        }
      }

      TestStatus compare(const SystemModelDataT& a, const SystemModelDataT& b)
      {
        using namespace GridKit::PhasorDynamics;
        using namespace GridKit::PhasorDynamics::Governor;
        using namespace GridKit::PhasorDynamics::Exciter;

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
        for (std::size_t i = 0; i < std::min(a.devices.size(), b.devices.size()); ++i)
        {
          const auto& ad = a.devices[i];
          const auto& bd = b.devices[i];

          success *= ad.device_class == bd.device_class;
          success *= ad.buses == bd.buses;
          success *= ad.signal_inputs == bd.signal_inputs;
          success *= ad.signal_outputs == bd.signal_outputs;
          success *= ad.parameters == bd.parameters;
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

        std::vector<BranchData<RealT, IdxT>> branch(1);
        branch[0].buses[BranchBuses::bus1]        = set_data.bus[0].bus_id;
        branch[0].buses[BranchBuses::bus2]        = set_data.bus[1].bus_id;
        branch[0].parameters[BranchParameters::R] = 0.0;
        branch[0].parameters[BranchParameters::X] = 0.1;
        branch[0].parameters[BranchParameters::G] = 0.0;
        branch[0].parameters[BranchParameters::B] = 0.0;

        std::vector<GenrouData<RealT, IdxT>> genrou(1);
        genrou[0].buses[GenrouBuses::bus]             = 0;
        genrou[0].parameters[GenrouParameters::H]     = 3.;
        genrou[0].parameters[GenrouParameters::D]     = 0.;
        genrou[0].parameters[GenrouParameters::Ra]    = 0.;
        genrou[0].parameters[GenrouParameters::Tdop]  = 7.;
        genrou[0].parameters[GenrouParameters::Tdopp] = .04;
        genrou[0].parameters[GenrouParameters::Tqopp] = .05;
        genrou[0].parameters[GenrouParameters::Tqop]  = .75;
        genrou[0].parameters[GenrouParameters::Xd]    = 2.1;
        genrou[0].parameters[GenrouParameters::Xdp]   = 0.2;
        genrou[0].parameters[GenrouParameters::Xdpp]  = 0.18;
        genrou[0].parameters[GenrouParameters::Xq]    = 0.5;
        genrou[0].parameters[GenrouParameters::Xqp]   = 0.5;
        genrou[0].parameters[GenrouParameters::Xqpp]  = 0.18;
        genrou[0].parameters[GenrouParameters::Xl]    = 0.15;
        genrou[0].parameters[GenrouParameters::S10]   = 0.;
        genrou[0].parameters[GenrouParameters::S12]   = 0.;
        genrou[0].monitored_variables.insert(GenrouVar::speed);

        // Devices in the order of the case file
        add(set_data, BRANCH_MANIFEST, branch);
        add(set_data, GENROU_MANIFEST, genrou);

        std::string      in_file   = "TwoBusBasic/TwoBusBasic.case.json";
        SystemModelDataT file_data = parseSystemModelData(in_file);
        applyState("TwoBusBasic/TwoBusBasic.state.json", file_data);

        auto success = compare(set_data, file_data);

        // The machine is the second device of the case
        set_data.devices[1].initial_values = file_data.devices[1].initial_values;
        auto error_set                     = runSimulation(set_data, 0, 0.0, 1e-3, "TwoBusBasic/reference/TwoBusBasic.ref.csv");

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

        std::vector<BranchData<RealT, IdxT>> branch(1);
        branch[0].buses[BranchBuses::bus1]        = set_data.bus[0].bus_id;
        branch[0].buses[BranchBuses::bus2]        = set_data.bus[1].bus_id;
        branch[0].parameters[BranchParameters::R] = 0.0;
        branch[0].parameters[BranchParameters::X] = 0.1;
        branch[0].parameters[BranchParameters::G] = 0.0;
        branch[0].parameters[BranchParameters::B] = 0.0;

        std::vector<GenrouData<RealT, IdxT>> genrou(1);
        genrou[0].buses[GenrouBuses::bus]                    = 0;
        genrou[0].signal_outputs[GenrouSignalOutputs::speed] = 0;
        genrou[0].signal_inputs[GenrouSignalInputs::pmech]   = 1;
        genrou[0].signal_inputs[GenrouSignalInputs::efd]     = 2;
        genrou[0].parameters[GenrouParameters::H]            = 3.;
        genrou[0].parameters[GenrouParameters::D]            = 0.;
        genrou[0].parameters[GenrouParameters::Ra]           = 0.;
        genrou[0].parameters[GenrouParameters::Tdop]         = 7.;
        genrou[0].parameters[GenrouParameters::Tdopp]        = .04;
        genrou[0].parameters[GenrouParameters::Tqopp]        = .05;
        genrou[0].parameters[GenrouParameters::Tqop]         = .75;
        genrou[0].parameters[GenrouParameters::Xd]           = 2.1;
        genrou[0].parameters[GenrouParameters::Xdp]          = 0.2;
        genrou[0].parameters[GenrouParameters::Xdpp]         = 0.18;
        genrou[0].parameters[GenrouParameters::Xq]           = 0.5;
        genrou[0].parameters[GenrouParameters::Xqp]          = 0.5;
        genrou[0].parameters[GenrouParameters::Xqpp]         = 0.18;
        genrou[0].parameters[GenrouParameters::Xl]           = 0.15;
        genrou[0].parameters[GenrouParameters::S10]          = 0.;
        genrou[0].parameters[GenrouParameters::S12]          = 0.;
        genrou[0].parameters[GenrouParameters::mva]          = 100.0;
        genrou[0].monitored_variables.insert(GenrouVar::speed);

        std::vector<Governor::Tgov1Data<RealT, IdxT>> gov(1);
        gov[0].signal_inputs[Tgov1SignalInputs::speed]   = 0;
        gov[0].signal_outputs[Tgov1SignalOutputs::pmech] = 1;
        gov[0].parameters[Tgov1Parameters::Trate]        = 100.0;
        gov[0].parameters[Tgov1Parameters::R]            = 0.05;
        gov[0].parameters[Tgov1Parameters::Pvmin]        = 0.0;
        gov[0].parameters[Tgov1Parameters::Pvmax]        = 1.0;
        gov[0].parameters[Tgov1Parameters::T1]           = 0.5;
        gov[0].parameters[Tgov1Parameters::T2]           = 2.5;
        gov[0].parameters[Tgov1Parameters::T3]           = 7.5;
        gov[0].parameters[Tgov1Parameters::Dt]           = 0.0;

        std::vector<Exciter::Ieeet1Data<RealT, IdxT>> exciter(1);
        exciter[0].buses[Ieeet1Buses::bus]                  = 0;
        exciter[0].signal_inputs[Ieeet1SignalInputs::speed] = 0;
        exciter[0].signal_outputs[Ieeet1SignalOutputs::efd] = 2;
        exciter[0].parameters[Ieeet1Parameters::Tr]         = 0.0;
        exciter[0].parameters[Ieeet1Parameters::Ka]         = 50.;
        exciter[0].parameters[Ieeet1Parameters::Ta]         = 0.04;
        exciter[0].parameters[Ieeet1Parameters::Ke]         = -0.06;
        exciter[0].parameters[Ieeet1Parameters::Te]         = 0.6;
        exciter[0].parameters[Ieeet1Parameters::Kf]         = 0.09;
        exciter[0].parameters[Ieeet1Parameters::Tf]         = 1.46;
        exciter[0].parameters[Ieeet1Parameters::Vrmin]      = -1.;
        exciter[0].parameters[Ieeet1Parameters::Vrmax]      = 1.;
        exciter[0].parameters[Ieeet1Parameters::E1]         = 2.8;
        exciter[0].parameters[Ieeet1Parameters::E2]         = 3.373;
        exciter[0].parameters[Ieeet1Parameters::Se1]        = 0.04;
        exciter[0].parameters[Ieeet1Parameters::Se2]        = 0.33;
        exciter[0].parameters[Ieeet1Parameters::Ispdlim]    = 0.;
        exciter[0].monitored_variables.insert(Ieeet1Var::efd);

        // Devices in the order of the case file
        add(set_data, BRANCH_MANIFEST, branch);
        add(set_data, GENROU_MANIFEST, genrou);
        add(set_data, Governor::TGOV1_MANIFEST, gov);
        add(set_data, Exciter::IEEET1_MANIFEST, exciter);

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

        std::vector<BranchData<RealT, IdxT>> branch(1);
        branch[0].buses[BranchBuses::bus1]        = set_data.bus[0].bus_id;
        branch[0].buses[BranchBuses::bus2]        = set_data.bus[1].bus_id;
        branch[0].parameters[BranchParameters::R] = 0.0;
        branch[0].parameters[BranchParameters::X] = 0.1;
        branch[0].parameters[BranchParameters::G] = 0.0;
        branch[0].parameters[BranchParameters::B] = 0.0;

        std::vector<GenrouData<RealT, IdxT>> genrou(1);
        genrou[0].buses[GenrouBuses::bus]                    = 0;
        genrou[0].signal_outputs[GenrouSignalOutputs::speed] = 0;
        genrou[0].signal_inputs[GenrouSignalInputs::pmech]   = 1;
        genrou[0].parameters[GenrouParameters::H]            = 3.;
        genrou[0].parameters[GenrouParameters::D]            = 0.;
        genrou[0].parameters[GenrouParameters::Ra]           = 0.;
        genrou[0].parameters[GenrouParameters::Tdop]         = 7.;
        genrou[0].parameters[GenrouParameters::Tdopp]        = .04;
        genrou[0].parameters[GenrouParameters::Tqopp]        = .05;
        genrou[0].parameters[GenrouParameters::Tqop]         = .75;
        genrou[0].parameters[GenrouParameters::Xd]           = 2.1;
        genrou[0].parameters[GenrouParameters::Xdp]          = 0.2;
        genrou[0].parameters[GenrouParameters::Xdpp]         = 0.18;
        genrou[0].parameters[GenrouParameters::Xq]           = 0.5;
        genrou[0].parameters[GenrouParameters::Xqp]          = 0.5;
        genrou[0].parameters[GenrouParameters::Xqpp]         = 0.18;
        genrou[0].parameters[GenrouParameters::Xl]           = 0.15;
        genrou[0].parameters[GenrouParameters::S10]          = 0.;
        genrou[0].parameters[GenrouParameters::S12]          = 0.;
        genrou[0].parameters[GenrouParameters::mva]          = 100.0;
        genrou[0].monitored_variables.insert(GenrouVar::speed);

        std::vector<Governor::Tgov1Data<RealT, IdxT>> gov(1);
        gov[0].signal_inputs[Tgov1SignalInputs::speed]   = 0;
        gov[0].signal_outputs[Tgov1SignalOutputs::pmech] = 1;
        gov[0].parameters[Tgov1Parameters::Trate]        = 100.0;
        gov[0].parameters[Tgov1Parameters::R]            = 0.05;
        gov[0].parameters[Tgov1Parameters::Pvmin]        = 0.0;
        gov[0].parameters[Tgov1Parameters::Pvmax]        = 1.0;
        gov[0].parameters[Tgov1Parameters::T1]           = 0.5;
        gov[0].parameters[Tgov1Parameters::T2]           = 2.5;
        gov[0].parameters[Tgov1Parameters::T3]           = 7.5;
        gov[0].parameters[Tgov1Parameters::Dt]           = 0.0;

        // Devices in the order of the case file
        add(set_data, BRANCH_MANIFEST, branch);
        add(set_data, GENROU_MANIFEST, genrou);
        add(set_data, Governor::TGOV1_MANIFEST, gov);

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

        std::vector<BranchData<RealT, IdxT>> branch(3);
        branch[0].buses[BranchBuses::bus1]        = set_data.bus[0].bus_id;
        branch[0].buses[BranchBuses::bus2]        = set_data.bus[1].bus_id;
        branch[0].parameters[BranchParameters::R] = 0.05;
        branch[0].parameters[BranchParameters::X] = 0.21;
        branch[0].parameters[BranchParameters::G] = 0.0;
        branch[0].parameters[BranchParameters::B] = 0.1;
        branch[1].buses[BranchBuses::bus1]        = set_data.bus[0].bus_id;
        branch[1].buses[BranchBuses::bus2]        = set_data.bus[2].bus_id;
        branch[1].parameters[BranchParameters::R] = 0.06;
        branch[1].parameters[BranchParameters::X] = 0.15;
        branch[1].parameters[BranchParameters::G] = 0.;
        branch[1].parameters[BranchParameters::B] = 0.12;
        branch[2].buses[BranchBuses::bus1]        = set_data.bus[1].bus_id;
        branch[2].buses[BranchBuses::bus2]        = set_data.bus[2].bus_id;
        branch[2].parameters[BranchParameters::R] = 0.08;
        branch[2].parameters[BranchParameters::X] = 0.27;
        branch[2].parameters[BranchParameters::G] = 0.;
        branch[2].parameters[BranchParameters::B] = 0.45;

        std::vector<GenrouData<RealT, IdxT>> genrou(2);
        genrou[0].buses[GenrouBuses::bus]             = 1;
        genrou[0].parameters[GenrouParameters::H]     = 2.7;
        genrou[0].parameters[GenrouParameters::D]     = 0.;
        genrou[0].parameters[GenrouParameters::Ra]    = 0.;
        genrou[0].parameters[GenrouParameters::Tdop]  = 7.;
        genrou[0].parameters[GenrouParameters::Tdopp] = .04;
        genrou[0].parameters[GenrouParameters::Tqopp] = .05;
        genrou[0].parameters[GenrouParameters::Tqop]  = .75;
        genrou[0].parameters[GenrouParameters::Xd]    = 1.9;
        genrou[0].parameters[GenrouParameters::Xdp]   = 0.17;
        genrou[0].parameters[GenrouParameters::Xdpp]  = 0.15;
        genrou[0].parameters[GenrouParameters::Xq]    = 0.4;
        genrou[0].parameters[GenrouParameters::Xqp]   = 0.35;
        genrou[0].parameters[GenrouParameters::Xqpp]  = 0.15;
        genrou[0].parameters[GenrouParameters::Xl]    = 0.14999;
        genrou[0].parameters[GenrouParameters::S10]   = 0.;
        genrou[0].parameters[GenrouParameters::S12]   = 0.;
        genrou[0].monitored_variables.insert(GenrouVar::speed);
        genrou[1].buses[GenrouBuses::bus]             = 2;
        genrou[1].parameters[GenrouParameters::H]     = 1.6;
        genrou[1].parameters[GenrouParameters::D]     = 0.;
        genrou[1].parameters[GenrouParameters::Ra]    = 0.;
        genrou[1].parameters[GenrouParameters::Tdop]  = 7.5;
        genrou[1].parameters[GenrouParameters::Tdopp] = .04;
        genrou[1].parameters[GenrouParameters::Tqopp] = .05;
        genrou[1].parameters[GenrouParameters::Tqop]  = .75;
        genrou[1].parameters[GenrouParameters::Xd]    = 2.3;
        genrou[1].parameters[GenrouParameters::Xdp]   = 0.2;
        genrou[1].parameters[GenrouParameters::Xdpp]  = 0.18;
        genrou[1].parameters[GenrouParameters::Xq]    = 0.5;
        genrou[1].parameters[GenrouParameters::Xqp]   = 0.5;
        genrou[1].parameters[GenrouParameters::Xqpp]  = 0.18;
        genrou[1].parameters[GenrouParameters::Xl]    = 0.15;
        genrou[1].parameters[GenrouParameters::S10]   = 0.;
        genrou[1].parameters[GenrouParameters::S12]   = 0.;
        genrou[1].monitored_variables.insert(GenrouVar::speed);

        std::vector<LoadZData<RealT, IdxT>> loadz(1);
        loadz[0].buses[LoadZBuses::bus]         = 2;
        loadz[0].parameters[LoadZParameters::R] = 0.4447197839297772;
        loadz[0].parameters[LoadZParameters::X] = 0.20330047265361242;

        // Devices in the order of the case file
        add(set_data, BRANCH_MANIFEST, branch);
        add(set_data, LOADZ_MANIFEST, loadz);
        add(set_data, GENROU_MANIFEST, genrou);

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

        std::vector<BranchData<RealT, IdxT>> branch(3);
        branch[0].buses[BranchBuses::bus1]        = set_data.bus[0].bus_id;
        branch[0].buses[BranchBuses::bus2]        = set_data.bus[1].bus_id;
        branch[0].parameters[BranchParameters::R] = 0.05;
        branch[0].parameters[BranchParameters::X] = 0.21;
        branch[0].parameters[BranchParameters::G] = 0.0;
        branch[0].parameters[BranchParameters::B] = 0.1;
        branch[1].buses[BranchBuses::bus1]        = set_data.bus[0].bus_id;
        branch[1].buses[BranchBuses::bus2]        = set_data.bus[2].bus_id;
        branch[1].parameters[BranchParameters::R] = 0.06;
        branch[1].parameters[BranchParameters::X] = 0.15;
        branch[1].parameters[BranchParameters::G] = 0.;
        branch[1].parameters[BranchParameters::B] = 0.12;
        branch[2].buses[BranchBuses::bus1]        = set_data.bus[1].bus_id;
        branch[2].buses[BranchBuses::bus2]        = set_data.bus[2].bus_id;
        branch[2].parameters[BranchParameters::R] = 0.08;
        branch[2].parameters[BranchParameters::X] = 0.27;
        branch[2].parameters[BranchParameters::G] = 0.;
        branch[2].parameters[BranchParameters::B] = 0.45;

        std::vector<GenClassicalData<RealT, IdxT>> genclassical(2);
        genclassical[0].buses[GenClassicalBuses::bus]           = set_data.bus[1].bus_id;
        genclassical[0].parameters[GenClassicalParameters::H]   = 2.7;
        genclassical[0].parameters[GenClassicalParameters::D]   = 0.;
        genclassical[0].parameters[GenClassicalParameters::Ra]  = 0.;
        genclassical[0].parameters[GenClassicalParameters::Xdp] = 0.17;
        genclassical[0].monitored_variables.insert(GenVar::speed);
        genclassical[1].buses[GenClassicalBuses::bus]           = set_data.bus[2].bus_id;
        genclassical[1].parameters[GenClassicalParameters::H]   = 1.6;
        genclassical[1].parameters[GenClassicalParameters::D]   = 0.;
        genclassical[1].parameters[GenClassicalParameters::Ra]  = 0.;
        genclassical[1].parameters[GenClassicalParameters::Xdp] = 0.2;
        genclassical[1].monitored_variables.insert(GenVar::speed);

        std::vector<LoadZData<RealT, IdxT>> loadz(1);
        loadz[0].buses[LoadZBuses::bus]         = 2;
        loadz[0].parameters[LoadZParameters::R] = 0.4447197839297772;
        loadz[0].parameters[LoadZParameters::X] = 0.20330047265361242;

        // Devices in the order of the case file
        add(set_data, BRANCH_MANIFEST, branch);
        add(set_data, LOADZ_MANIFEST, loadz);
        add(set_data, GENCLASSICAL_MANIFEST, genclassical);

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

        Converter::RegcaData<RealT, IdxT> converter;
        converter.buses[RegcaBuses::bus]                      = RENEWABLE_BUS_ID;
        converter.signal_inputs[RegcaSignalInputs::ipcmd]     = signalId(LoopSignal::IPCMD);
        converter.signal_inputs[RegcaSignalInputs::iqcmd]     = signalId(LoopSignal::IQCMD);
        converter.signal_outputs[RegcaSignalOutputs::ir]      = signalId(LoopSignal::IR);
        converter.signal_outputs[RegcaSignalOutputs::ii]      = signalId(LoopSignal::II);
        converter.signal_outputs[RegcaSignalOutputs::pbranch] = signalId(LoopSignal::PBRANCH);
        converter.signal_outputs[RegcaSignalOutputs::qbranch] = signalId(LoopSignal::QBRANCH);
        converter.parameters[RegcaParameters::mva]            = COMPONENT_MVA;
        converter.parameters[RegcaParameters::Tg]             = FAST_TIME_CONSTANT;
        converter.parameters[RegcaParameters::TM]             = FAST_TIME_CONSTANT;
        converter.parameters[RegcaParameters::Rqmax]          = static_cast<RealT>(999.0);
        converter.parameters[RegcaParameters::Rqmin]          = static_cast<RealT>(-999.0);
        converter.parameters[RegcaParameters::Rpmax]          = static_cast<RealT>(999.0);
        converter.parameters[RegcaParameters::sL]             = true;
        converter.parameters[RegcaParameters::IL1]            = static_cast<RealT>(1.1);
        converter.parameters[RegcaParameters::VL0]            = static_cast<RealT>(0.4);
        converter.parameters[RegcaParameters::VL1]            = static_cast<RealT>(0.9);
        converter.parameters[RegcaParameters::VA0]            = static_cast<RealT>(0.4);
        converter.parameters[RegcaParameters::VA1]            = static_cast<RealT>(0.9);
        converter.parameters[RegcaParameters::Vhvmax]         = static_cast<RealT>(1.2);

        // The bus is at 1 + j0, where the terminal current is P - jQ.
        converter.initial_values[RegcaInitialValues::ir] = INITIAL_ACTIVE_POWER;
        converter.initial_values[RegcaInitialValues::ii] = -INITIAL_REACTIVE_POWER;

        converter.initial_values[RegcaInitialValues::ipcmd]   = INITIAL_ACTIVE_POWER;
        converter.initial_values[RegcaInitialValues::iqcmd]   = INITIAL_REACTIVE_POWER;
        converter.initial_values[RegcaInitialValues::pbranch] = INITIAL_ACTIVE_POWER;
        converter.initial_values[RegcaInitialValues::qbranch] = INITIAL_REACTIVE_POWER;

        Controller::ReecbData<RealT, IdxT> controller;
        controller.buses[ReecbBuses::bus]                    = RENEWABLE_BUS_ID;
        controller.signal_inputs[ReecbSignalInputs::pe]      = signalId(LoopSignal::PBRANCH);
        controller.signal_inputs[ReecbSignalInputs::qgen]    = signalId(LoopSignal::QBRANCH);
        controller.signal_inputs[ReecbSignalInputs::qext]    = signalId(LoopSignal::QEXT);
        controller.signal_inputs[ReecbSignalInputs::pref]    = signalId(LoopSignal::PEXT);
        controller.signal_outputs[ReecbSignalOutputs::ipcmd] = signalId(LoopSignal::IPCMD);
        controller.signal_outputs[ReecbSignalOutputs::iqcmd] = signalId(LoopSignal::IQCMD);
        controller.parameters[ReecbParameters::mva]          = COMPONENT_MVA;
        controller.parameters[ReecbParameters::Trv]          = FAST_TIME_CONSTANT;
        controller.parameters[ReecbParameters::Tp]           = FAST_TIME_CONSTANT;
        controller.parameters[ReecbParameters::Kvi]          = static_cast<RealT>(5.0);
        controller.parameters[ReecbParameters::QFlag]        = true;
        controller.parameters[ReecbParameters::VFlag]        = true;

        controller.initial_values[ReecbInitialValues::xpiq]  = ONE<RealT>;
        controller.initial_values[ReecbInitialValues::xpiv]  = INITIAL_REACTIVE_POWER * SYSTEM_MVA / COMPONENT_MVA;
        controller.initial_values[ReecbInitialValues::ipcmd] = INITIAL_ACTIVE_POWER;
        controller.initial_values[ReecbInitialValues::iqcmd] = INITIAL_REACTIVE_POWER;
        controller.initial_values[ReecbInitialValues::pe]    = INITIAL_ACTIVE_POWER;
        controller.initial_values[ReecbInitialValues::qgen]  = INITIAL_REACTIVE_POWER;
        controller.initial_values[ReecbInitialValues::pref]  = INITIAL_ACTIVE_POWER;
        controller.initial_values[ReecbInitialValues::qext]  = INITIAL_REACTIVE_POWER;

        Controller::RepcaData<RealT, IdxT> plant;
        plant.buses[RepcaBuses::bus]                   = RENEWABLE_BUS_ID;
        plant.signal_inputs[RepcaSignalInputs::ir]     = signalId(LoopSignal::IR);
        plant.signal_inputs[RepcaSignalInputs::ii]     = signalId(LoopSignal::II);
        plant.signal_inputs[RepcaSignalInputs::p]      = signalId(LoopSignal::PBRANCH);
        plant.signal_inputs[RepcaSignalInputs::q]      = signalId(LoopSignal::QBRANCH);
        plant.signal_inputs[RepcaSignalInputs::pref]   = signalId(LoopSignal::PLANT_PREF);
        plant.signal_outputs[RepcaSignalOutputs::qext] = signalId(LoopSignal::QEXT);
        plant.signal_outputs[RepcaSignalOutputs::pext] = signalId(LoopSignal::PEXT);
        plant.parameters[RepcaParameters::mva]         = COMPONENT_MVA;
        plant.parameters[RepcaParameters::Freqflag]    = true;
        plant.parameters[RepcaParameters::Ddn]         = ZERO<RealT>;
        plant.parameters[RepcaParameters::Dup]         = ZERO<RealT>;
        plant.parameters[RepcaParameters::Tp]          = FAST_TIME_CONSTANT;
        plant.parameters[RepcaParameters::Tlag]        = PLANT_TIME_CONSTANT;

        plant.initial_values[RepcaInitialValues::xqpi] = INITIAL_REACTIVE_POWER * SYSTEM_MVA / COMPONENT_MVA;
        plant.initial_values[RepcaInitialValues::xppi] = INITIAL_ACTIVE_POWER * SYSTEM_MVA / COMPONENT_MVA;
        plant.initial_values[RepcaInitialValues::qext] = INITIAL_REACTIVE_POWER;
        plant.initial_values[RepcaInitialValues::pext] = INITIAL_ACTIVE_POWER;
        plant.initial_values[RepcaInitialValues::ir]   = INITIAL_ACTIVE_POWER;
        plant.initial_values[RepcaInitialValues::ii]   = -INITIAL_REACTIVE_POWER;
        plant.initial_values[RepcaInitialValues::p]    = INITIAL_ACTIVE_POWER;
        plant.initial_values[RepcaInitialValues::q]    = INITIAL_REACTIVE_POWER;
        plant.initial_values[RepcaInitialValues::pref] = INITIAL_ACTIVE_POWER;
        plant.initial_values[RepcaInitialValues::qref] = INITIAL_REACTIVE_POWER;

        ConstantSignalSourceData<RealT, IdxT> reference;
        reference.parameters[ConstantSignalSourceParameters::Sr] = INITIAL_ACTIVE_POWER;
        reference.signal_outputs[ConstantSignalSourceSignalOutputs::sr] =
            signalId(LoopSignal::PLANT_PREF);

        data.devices.push_back(deviceData(REGCA_MANIFEST, converter));
        data.devices.push_back(deviceData(REECB_MANIFEST, controller));
        data.devices.push_back(deviceData(REPCA_MANIFEST, plant));
        data.devices.push_back(deviceData(CONSTANT_SIGNAL_SOURCE_MANIFEST, reference));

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
