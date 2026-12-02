#pragma once

#include <array>
#include <string>

#include <GridKit/Model/PhasorDynamics/SystemModelData.hpp>

namespace GridKit
{
  namespace Testing
  {
    namespace PD = GridKit::PhasorDynamics;

    struct SystemTestData
    {
      using RealT                   = double;
      using IdxT                    = size_t;
      static constexpr RealT VMIN   = 0.95;
      static constexpr RealT VMAX   = 1.05;
      static constexpr RealT LOAD_P = 1.2;
      static constexpr RealT LOAD_Q = 0.3;

      /// Reactance of the capacitive impedance at bus 3, a susceptance of 0.1
      static constexpr RealT SHUNT_X = -10.0;

      /// Power bases of the machines at buses 1 and 3 [MVA]
      static constexpr RealT MVA_GENROU_1 = 200.0;
      static constexpr RealT MVA_GENROU_3 = 100.0;

      /// Governor droop, and exciter gain and field resistance slope margin
      static constexpr RealT DROOP = 0.05;
      static constexpr RealT KA    = 50.0;
      static constexpr RealT KE    = -0.06;

      /// SEXS-PTI gain and field voltage limits
      static constexpr RealT GAIN   = 100.0;
      static constexpr RealT EFDMIN = 0.0;
      static constexpr RealT EFDMAX = 4.0;

      /// Power base of the classical machine and of the converter at bus 2 [MVA]
      static constexpr RealT MVA_BUS_2 = 50.0;

      /// Hydro turbine gain and no-load flow
      static constexpr RealT TURBINE_GAIN = 1.2;
      static constexpr RealT NO_LOAD_FLOW = 0.05;

      /// Constraints of the buses in order, P, Q, and VM2 each
      static constexpr std::array<IdxT, 6> BALANCE_ROWS{0, 1, 3, 4, 6, 7};
      static constexpr std::array<IdxT, 3> MAGNITUDE_ROWS{2, 5, 8};

      /// Variables and constraints of `data()`: three buses and two round-rotor machines
      static constexpr IdxT NUM_VARIABLES   = 16;
      static constexpr IdxT NUM_CONSTRAINTS = 17;

      /// A point away from the flat start: the bus voltages, then the current, mechanical power, field voltage, and
      /// saturation of each machine
      static constexpr std::array<RealT, NUM_VARIABLES> POINT{1.02, 0.0, 0.97, -0.07, 1.01, -0.03, 0.4, -0.1, 0.8, 1.5, 0.05, 0.2, -0.05, 0.4, 1.4, 0.04};

      /// Three buses in a ring, a ZIP load at bus 2 whose state current at a flat state voltage is its demand, a
      /// capacitive impedance at bus 3, and a round-rotor machine at buses 1 and 3
      static PD::SystemModelData<RealT, IdxT> data()
      {
        PD::SystemModelData<RealT, IdxT> data;

        for (IdxT number = 1; number <= 3; ++number)
        {
          auto& bus    = data.bus.emplace_back();
          bus.bus_id   = number;
          bus.bus_type = PD::BusData<RealT, IdxT>::BusType::DEFAULT;
        }

        addBranch(data, "branch_1_2", 1, 2, 0.01, 0.1, 0.02);
        addBranch(data, "branch_2_3", 2, 3, 0.01, 0.1, 0.0);
        addBranch(data, "branch_1_3", 1, 3, 0.02, 0.2, 0.0);

        auto& load                                        = data.loadzip.emplace_back();
        load.disambiguation_string                        = "load_2";
        load.buses[PD::LoadZIPBuses::bus]                 = 2;
        load.initial_values[PD::LoadZIPInitialValues::ir] = -LOAD_P;
        load.initial_values[PD::LoadZIPInitialValues::ii] = LOAD_Q;

        auto& shunt                              = data.loadz.emplace_back();
        shunt.disambiguation_string              = "shunt_3";
        shunt.buses[PD::LoadZBuses::bus]         = 3;
        shunt.parameters[PD::LoadZParameters::R] = 0.0;
        shunt.parameters[PD::LoadZParameters::X] = SHUNT_X;

        addGenrou(data, "1_1_genrou", 1, MVA_GENROU_1);
        addGenrou(data, "3_1_genrou", 3, MVA_GENROU_3);

        return data;
      }

      /// The machines of `data()`, each with a governor and an exciter
      static PD::SystemModelData<RealT, IdxT> controllerData()
      {
        auto data = SystemTestData::data();

        addControllers(data, 0, "1_1", 1, MVA_GENROU_1, 0);
        addControllers(data, 1, "3_1", 3, MVA_GENROU_3, 2);

        return data;
      }

      /// A round-rotor machine with a governor and an IEEE Type 1 exciter at bus 1, a salient-pole machine with
      /// a governor and a SEXS-PTI exciter at bus 3, and a classical machine and a converter beside the load
      static PD::SystemModelData<RealT, IdxT> mixedData()
      {
        auto data = SystemTestData::data();
        data.genrou.pop_back();
        addControllers(data, 0, "1_1", 1, MVA_GENROU_1, 0);

        auto& gensal                                        = data.gensal.emplace_back();
        gensal.disambiguation_string                        = "3_1_gensal";
        gensal.buses[PD::GensalBuses::bus]                  = 3;
        gensal.signal_inputs[PD::GensalSignalInputs::pmech] = 2;
        gensal.signal_inputs[PD::GensalSignalInputs::efd]   = 3;
        gensal.parameters[PD::GensalParameters::Ra]         = 0.0;
        gensal.parameters[PD::GensalParameters::Xd]         = 1.2;
        gensal.parameters[PD::GensalParameters::Xdp]        = 0.3;
        gensal.parameters[PD::GensalParameters::Xq]         = 0.7;
        gensal.parameters[PD::GensalParameters::S10]        = 0.1;
        gensal.parameters[PD::GensalParameters::S12]        = 0.4;
        gensal.parameters[PD::GensalParameters::mva]        = MVA_GENROU_3;

        auto& governor                                                   = data.gov.emplace_back();
        governor.disambiguation_string                                   = "3_1_tgov1";
        governor.signal_outputs[PD::Governor::Tgov1SignalOutputs::pmech] = 2;
        governor.parameters[PD::Governor::Tgov1Parameters::Trate]        = MVA_GENROU_3;
        governor.parameters[PD::Governor::Tgov1Parameters::R]            = DROOP;

        auto& exciter                                                  = data.sexspti.emplace_back();
        exciter.disambiguation_string                                  = "3_1_sexspti";
        exciter.buses[PD::Exciter::SexsPtiBuses::bus]                  = 3;
        exciter.signal_outputs[PD::Exciter::SexsPtiSignalOutputs::efd] = 3;
        exciter.parameters[PD::Exciter::SexsPtiParameters::K]          = GAIN;
        exciter.parameters[PD::Exciter::SexsPtiParameters::Efdmax]     = EFDMAX;
        exciter.parameters[PD::Exciter::SexsPtiParameters::Efdmin]     = EFDMIN;

        auto& classical                                       = data.genclassical.emplace_back();
        classical.disambiguation_string                       = "2_1_genclassical";
        classical.buses[PD::GenClassicalBuses::bus]           = 2;
        classical.parameters[PD::GenClassicalParameters::Ra]  = 0.0;
        classical.parameters[PD::GenClassicalParameters::Xdp] = 0.3;
        classical.parameters[PD::GenClassicalParameters::mva] = MVA_BUS_2;

        auto& converter                                              = data.regca.emplace_back();
        converter.disambiguation_string                              = "2_2_regca";
        converter.buses[PD::Converter::RegcaBuses::bus]              = 2;
        converter.parameters[PD::Converter::RegcaParameters::mva]    = MVA_BUS_2;
        converter.parameters[PD::Converter::RegcaParameters::sL]     = true;
        converter.parameters[PD::Converter::RegcaParameters::IL1]    = 1.1;
        converter.parameters[PD::Converter::RegcaParameters::VL1]    = 0.9;
        converter.parameters[PD::Converter::RegcaParameters::VA1]    = 0.9;
        converter.parameters[PD::Converter::RegcaParameters::Vhvmax] = 1.2;

        return data;
      }

      /// The system of `mixedData()` with a hydro governor on the salient-pole machine, a gas governor and an
      /// IEEE Type DC1A exciter on the classical machine, and an electrical and a plant control on the converter
      static PD::SystemModelData<RealT, IdxT> plantData()
      {
        auto data = mixedData();

        data.gov.pop_back();

        auto& hydro                                                   = data.hygov.emplace_back();
        hydro.disambiguation_string                                   = "3_1_hygov";
        hydro.signal_outputs[PD::Governor::HygovSignalOutputs::pmech] = 2;
        hydro.parameters[PD::Governor::HygovParameters::Trate]        = MVA_GENROU_3;
        hydro.parameters[PD::Governor::HygovParameters::At]           = TURBINE_GAIN;
        hydro.parameters[PD::Governor::HygovParameters::Qnl]          = NO_LOAD_FLOW;

        data.genclassical[0].signal_inputs[PD::GenClassicalSignalInputs::pmech] = 4;
        data.genclassical[0].signal_inputs[PD::GenClassicalSignalInputs::efd]   = 5;

        auto& gas                                                     = data.gastpti.emplace_back();
        gas.disambiguation_string                                     = "2_1_gastpti";
        gas.signal_outputs[PD::Governor::GastPtiSignalOutputs::pmech] = 4;
        gas.parameters[PD::Governor::GastPtiParameters::Trate]        = MVA_BUS_2;

        auto& exciter                                                 = data.esdc1a.emplace_back();
        exciter.disambiguation_string                                 = "2_1_esdc1a";
        exciter.buses[PD::Exciter::Esdc1aBuses::bus]                  = 2;
        exciter.signal_outputs[PD::Exciter::Esdc1aSignalOutputs::efd] = 5;
        exciter.parameters[PD::Exciter::Esdc1aParameters::Ka]         = KA;

        auto& converter                                                      = data.regca[0];
        converter.signal_inputs[PD::Converter::RegcaSignalInputs::ipcmd]     = 6;
        converter.signal_inputs[PD::Converter::RegcaSignalInputs::iqcmd]     = 7;
        converter.signal_outputs[PD::Converter::RegcaSignalOutputs::pbranch] = 8;
        converter.signal_outputs[PD::Converter::RegcaSignalOutputs::qbranch] = 9;
        converter.signal_outputs[PD::Converter::RegcaSignalOutputs::ir]      = 10;
        converter.signal_outputs[PD::Converter::RegcaSignalOutputs::ii]      = 11;

        auto& electrical                                                     = data.reecb.emplace_back();
        electrical.disambiguation_string                                     = "2_2_reecb";
        electrical.buses[PD::Controller::ReecbBuses::bus]                    = 2;
        electrical.signal_outputs[PD::Controller::ReecbSignalOutputs::ipcmd] = 6;
        electrical.signal_outputs[PD::Controller::ReecbSignalOutputs::iqcmd] = 7;
        electrical.signal_inputs[PD::Controller::ReecbSignalInputs::pe]      = 8;
        electrical.signal_inputs[PD::Controller::ReecbSignalInputs::qgen]    = 9;
        electrical.signal_inputs[PD::Controller::ReecbSignalInputs::qext]    = 12;
        electrical.parameters[PD::Controller::ReecbParameters::mva]          = MVA_BUS_2;

        auto& plant                                                    = data.repca.emplace_back();
        plant.disambiguation_string                                    = "2_2_repca";
        plant.buses[PD::Controller::RepcaBuses::bus]                   = 2;
        plant.signal_inputs[PD::Controller::RepcaSignalInputs::ir]     = 10;
        plant.signal_inputs[PD::Controller::RepcaSignalInputs::ii]     = 11;
        plant.signal_inputs[PD::Controller::RepcaSignalInputs::p]      = 8;
        plant.signal_inputs[PD::Controller::RepcaSignalInputs::q]      = 9;
        plant.signal_outputs[PD::Controller::RepcaSignalOutputs::qext] = 12;
        plant.parameters[PD::Controller::RepcaParameters::mva]         = MVA_BUS_2;

        return data;
      }

      static void addBranch(PD::SystemModelData<RealT, IdxT>& data,
                            const char*                       id,
                            IdxT                              bus1,
                            IdxT                              bus2,
                            RealT                             r,
                            RealT                             x,
                            RealT                             b)
      {
        auto& branch                               = data.branch.emplace_back();
        branch.disambiguation_string               = id;
        branch.buses[PD::BranchBuses::bus1]        = bus1;
        branch.buses[PD::BranchBuses::bus2]        = bus2;
        branch.parameters[PD::BranchParameters::R] = r;
        branch.parameters[PD::BranchParameters::X] = x;
        branch.parameters[PD::BranchParameters::B] = b;
      }

      static void addGenrou(PD::SystemModelData<RealT, IdxT>& data, const char* id, IdxT bus, RealT mva)
      {
        auto& genrou                                  = data.genrou.emplace_back();
        genrou.disambiguation_string                  = id;
        genrou.buses[PD::GenrouBuses::bus]            = bus;
        genrou.parameters[PD::GenrouParameters::Ra]   = 0.0;
        genrou.parameters[PD::GenrouParameters::Xd]   = 1.8;
        genrou.parameters[PD::GenrouParameters::Xdpp] = 0.2;
        genrou.parameters[PD::GenrouParameters::Xq]   = 1.7;
        genrou.parameters[PD::GenrouParameters::Xqpp] = 0.2;
        genrou.parameters[PD::GenrouParameters::Xl]   = 0.15;
        genrou.parameters[PD::GenrouParameters::S10]  = 0.1;
        genrou.parameters[PD::GenrouParameters::S12]  = 0.4;
        genrou.parameters[PD::GenrouParameters::mva]  = mva;
      }

      /// Governor and exciter of machine `machine` at `bus`, on the signals `signal` and `signal + 1`
      static void addControllers(PD::SystemModelData<RealT, IdxT>& data,
                                 IdxT                              machine,
                                 const std::string&                unit,
                                 IdxT                              bus,
                                 RealT                             mva,
                                 IdxT                              signal)
      {
        data.genrou[machine].signal_inputs[PD::GenrouSignalInputs::pmech] = signal;
        data.genrou[machine].signal_inputs[PD::GenrouSignalInputs::efd]   = signal + 1;

        auto& governor                                                   = data.gov.emplace_back();
        governor.disambiguation_string                                   = unit + "_tgov1";
        governor.signal_outputs[PD::Governor::Tgov1SignalOutputs::pmech] = signal;
        governor.parameters[PD::Governor::Tgov1Parameters::Trate]        = mva;
        governor.parameters[PD::Governor::Tgov1Parameters::R]            = DROOP;

        auto& exciter                                                 = data.exciter.emplace_back();
        exciter.disambiguation_string                                 = unit + "_ieeet1";
        exciter.buses[PD::Exciter::Ieeet1Buses::bus]                  = bus;
        exciter.signal_outputs[PD::Exciter::Ieeet1SignalOutputs::efd] = signal + 1;
        exciter.parameters[PD::Exciter::Ieeet1Parameters::Ka]         = KA;
        exciter.parameters[PD::Exciter::Ieeet1Parameters::Ke]         = KE;
      }
    };
  } // namespace Testing
} // namespace GridKit
