#pragma once

#include <array>
#include <string>

#include <GridKit/Model/OptimalPowerFlow/SystemModelData.hpp>

namespace GridKit
{
  namespace Testing
  {
    namespace OPF = GridKit::OptimalPowerFlow;

    struct SystemTestData
    {
      using RealT                   = double;
      using IdxT                    = size_t;
      static constexpr RealT SMAX   = 0.6;
      static constexpr RealT VMIN   = 0.95;
      static constexpr RealT VMAX   = 1.05;
      static constexpr RealT LOAD_P = 1.2;
      static constexpr RealT LOAD_Q = 0.3;

      /// Linear costs of gen_1 and gen_3, and the quadratic cost of both
      static constexpr RealT C1_GEN_1 = 10.0;
      static constexpr RealT C1_GEN_3 = 20.0;
      static constexpr RealT C2       = 0.01;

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

      /// Constraints of the buses in order, P, Q, and VM2 each, then S1 and S2
      /// of the rated branch, then of the unrated branches
      static constexpr std::array<IdxT, 6> BALANCE_ROWS{0, 1, 3, 4, 6, 7};
      static constexpr std::array<IdxT, 3> MAGNITUDE_ROWS{2, 5, 8};
      static constexpr std::array<IdxT, 2> FLOW_ROWS{9, 10};
      static constexpr std::array<IdxT, 4> UNRATED_ROWS{11, 12, 13, 14};

      /// A point away from the flat start
      static constexpr std::array<RealT, 10> POINT{1.02, 0.0, 0.97, -0.07, 1.01, -0.03, 0.8, 0.2, 0.4, -0.1};

      static OPF::SystemModelData<RealT, IdxT> data()
      {
        OPF::SystemModelData<RealT, IdxT> data;

        for (IdxT number = 1; number <= 3; ++number)
        {
          auto& bus                                     = data.bus.emplace_back();
          bus.number                                    = number;
          bus.parameters[OPF::BusParameters::reference] = number == 1;
          bus.parameters[OPF::BusParameters::Vmin]      = VMIN;
          bus.parameters[OPF::BusParameters::Vmax]      = VMAX;
        }
        data.bus[2].parameters[OPF::BusParameters::B] = 0.1;

        addBranch(data, "branch_1_2", 1, 2, 0.01, 0.1, 0.02);
        addBranch(data, "branch_2_3", 2, 3, 0.01, 0.1, 0.0);
        addBranch(data, "branch_1_3", 1, 3, 0.02, 0.2, 0.0);
        data.branch[0].parameters[OPF::BranchParameters::Smax] = SMAX;

        addGenerator(data, "gen_1", 1, C1_GEN_1);
        addGenerator(data, "gen_3", 3, C1_GEN_3);

        auto& load                              = data.load.emplace_back();
        load.id                                 = "load_2";
        load.ports[OPF::LoadPorts::bus]         = 2;
        load.parameters[OPF::LoadParameters::P] = LOAD_P;
        load.parameters[OPF::LoadParameters::Q] = LOAD_Q;

        return data;
      }

      /// The buses, branches, and load of `data()` with a round-rotor machine in place of each generator
      static OPF::SystemModelData<RealT, IdxT> machineData()
      {
        auto data = SystemTestData::data();

        data.generator.clear();
        data.branch[0].parameters.erase(OPF::BranchParameters::Smax);

        addGenrou(data, "1_1_genrou", 1, MVA_GENROU_1);
        addGenrou(data, "3_1_genrou", 3, MVA_GENROU_3);

        return data;
      }

      /// The machines of `machineData()`, each with a governor and an exciter
      static OPF::SystemModelData<RealT, IdxT> controllerData()
      {
        auto data = machineData();

        addControllers(data, 0, "1_1", 1, MVA_GENROU_1, 0);
        addControllers(data, 1, "3_1", 3, MVA_GENROU_3, 2);

        return data;
      }

      /// A round-rotor machine with a governor and an IEEE Type 1 exciter at bus 1, a salient-pole machine with
      /// a governor and a SEXS-PTI exciter at bus 3, and a classical machine and a converter beside the load
      static OPF::SystemModelData<RealT, IdxT> mixedData()
      {
        auto data = machineData();
        data.genrou.pop_back();
        addControllers(data, 0, "1_1", 1, MVA_GENROU_1, 0);

        auto& gensal                                  = data.gensal.emplace_back();
        gensal.id                                     = "3_1_gensal";
        gensal.ports[OPF::GensalPorts::bus]           = 3;
        gensal.signals[OPF::GensalSignals::pmech]     = 2;
        gensal.signals[OPF::GensalSignals::efd]       = 3;
        gensal.parameters[OPF::GensalParameters::Ra]  = 0.0;
        gensal.parameters[OPF::GensalParameters::Xd]  = 1.2;
        gensal.parameters[OPF::GensalParameters::Xdp] = 0.3;
        gensal.parameters[OPF::GensalParameters::Xq]  = 0.7;
        gensal.parameters[OPF::GensalParameters::S10] = 0.1;
        gensal.parameters[OPF::GensalParameters::S12] = 0.4;
        gensal.parameters[OPF::GensalParameters::mva] = MVA_GENROU_3;

        auto& governor                                             = data.tgov1.emplace_back();
        governor.id                                                = "3_1_tgov1";
        governor.signals[OPF::Governor::Tgov1Signals::pmech]       = 2;
        governor.parameters[OPF::Governor::Tgov1Parameters::Trate] = MVA_GENROU_3;
        governor.parameters[OPF::Governor::Tgov1Parameters::R]     = DROOP;

        auto& exciter                                               = data.sexspti.emplace_back();
        exciter.id                                                  = "3_1_sexspti";
        exciter.ports[OPF::Exciter::SexsPtiPorts::bus]              = 3;
        exciter.signals[OPF::Exciter::SexsPtiSignals::efd]          = 3;
        exciter.parameters[OPF::Exciter::SexsPtiParameters::K]      = GAIN;
        exciter.parameters[OPF::Exciter::SexsPtiParameters::Efdmax] = EFDMAX;
        exciter.parameters[OPF::Exciter::SexsPtiParameters::Efdmin] = EFDMIN;

        auto& classical                                        = data.genclassical.emplace_back();
        classical.id                                           = "2_1_genclassical";
        classical.ports[OPF::GenClassicalPorts::bus]           = 2;
        classical.parameters[OPF::GenClassicalParameters::Ra]  = 0.0;
        classical.parameters[OPF::GenClassicalParameters::Xdp] = 0.3;
        classical.parameters[OPF::GenClassicalParameters::mva] = MVA_BUS_2;

        auto& converter                                               = data.regca.emplace_back();
        converter.id                                                  = "2_2_regca";
        converter.ports[OPF::Converter::RegcaPorts::bus]              = 2;
        converter.parameters[OPF::Converter::RegcaParameters::mva]    = MVA_BUS_2;
        converter.parameters[OPF::Converter::RegcaParameters::sL]     = true;
        converter.parameters[OPF::Converter::RegcaParameters::IL1]    = 1.1;
        converter.parameters[OPF::Converter::RegcaParameters::VL1]    = 0.9;
        converter.parameters[OPF::Converter::RegcaParameters::VA1]    = 0.9;
        converter.parameters[OPF::Converter::RegcaParameters::Vhvmax] = 1.2;

        return data;
      }

      /// The system of `mixedData()` with a hydro governor on the salient-pole machine, a gas governor and an
      /// IEEE Type DC1A exciter on the classical machine, and an electrical and a plant control on the converter
      static OPF::SystemModelData<RealT, IdxT> plantData()
      {
        auto data = mixedData();

        data.tgov1.pop_back();

        auto& hydro                                             = data.hygov.emplace_back();
        hydro.id                                                = "3_1_hygov";
        hydro.signals[OPF::Governor::HygovSignals::pmech]       = 2;
        hydro.parameters[OPF::Governor::HygovParameters::Trate] = MVA_GENROU_3;
        hydro.parameters[OPF::Governor::HygovParameters::At]    = TURBINE_GAIN;
        hydro.parameters[OPF::Governor::HygovParameters::Qnl]   = NO_LOAD_FLOW;

        data.genclassical[0].signals[OPF::GenClassicalSignals::pmech] = 4;
        data.genclassical[0].signals[OPF::GenClassicalSignals::efd]   = 5;

        auto& gas                                               = data.gastpti.emplace_back();
        gas.id                                                  = "2_1_gastpti";
        gas.signals[OPF::Governor::GastPtiSignals::pmech]       = 4;
        gas.parameters[OPF::Governor::GastPtiParameters::Trate] = MVA_BUS_2;

        auto& exciter                                          = data.esdc1a.emplace_back();
        exciter.id                                             = "2_1_esdc1a";
        exciter.ports[OPF::Exciter::Esdc1aPorts::bus]          = 2;
        exciter.signals[OPF::Exciter::Esdc1aSignals::efd]      = 5;
        exciter.parameters[OPF::Exciter::Esdc1aParameters::Ka] = KA;

        auto& converter                                          = data.regca[0];
        converter.signals[OPF::Converter::RegcaSignals::ipcmd]   = 6;
        converter.signals[OPF::Converter::RegcaSignals::iqcmd]   = 7;
        converter.signals[OPF::Converter::RegcaSignals::pbranch] = 8;
        converter.signals[OPF::Converter::RegcaSignals::qbranch] = 9;
        converter.signals[OPF::Converter::RegcaSignals::ir]      = 10;
        converter.signals[OPF::Converter::RegcaSignals::ii]      = 11;

        auto& electrical                                             = data.reecb.emplace_back();
        electrical.id                                                = "2_2_reecb";
        electrical.ports[OPF::Controller::ReecbPorts::bus]           = 2;
        electrical.signals[OPF::Controller::ReecbSignals::ipcmd]     = 6;
        electrical.signals[OPF::Controller::ReecbSignals::iqcmd]     = 7;
        electrical.signals[OPF::Controller::ReecbSignals::pe]        = 8;
        electrical.signals[OPF::Controller::ReecbSignals::qgen]      = 9;
        electrical.signals[OPF::Controller::ReecbSignals::qext]      = 12;
        electrical.parameters[OPF::Controller::ReecbParameters::mva] = MVA_BUS_2;

        auto& plant                                             = data.repca.emplace_back();
        plant.id                                                = "2_2_repca";
        plant.ports[OPF::Controller::RepcaPorts::bus]           = 2;
        plant.signals[OPF::Controller::RepcaSignals::ir]        = 10;
        plant.signals[OPF::Controller::RepcaSignals::ii]        = 11;
        plant.signals[OPF::Controller::RepcaSignals::p]         = 8;
        plant.signals[OPF::Controller::RepcaSignals::q]         = 9;
        plant.signals[OPF::Controller::RepcaSignals::qext]      = 12;
        plant.parameters[OPF::Controller::RepcaParameters::mva] = MVA_BUS_2;

        return data;
      }

      static void addBranch(OPF::SystemModelData<RealT, IdxT>& data,
                            const char*                        id,
                            IdxT                               bus1,
                            IdxT                               bus2,
                            RealT                              r,
                            RealT                              x,
                            RealT                              b)
      {
        auto& branch                                = data.branch.emplace_back();
        branch.id                                   = id;
        branch.ports[OPF::BranchPorts::bus1]        = bus1;
        branch.ports[OPF::BranchPorts::bus2]        = bus2;
        branch.parameters[OPF::BranchParameters::R] = r;
        branch.parameters[OPF::BranchParameters::X] = x;
        branch.parameters[OPF::BranchParameters::B] = b;
      }

      static void addGenerator(OPF::SystemModelData<RealT, IdxT>& data, const char* id, IdxT bus, RealT c1)
      {
        auto& generator                                      = data.generator.emplace_back();
        generator.id                                         = id;
        generator.ports[OPF::GeneratorPorts::bus]            = bus;
        generator.parameters[OPF::GeneratorParameters::Pmin] = 0.0;
        generator.parameters[OPF::GeneratorParameters::Pmax] = 2.0;
        generator.parameters[OPF::GeneratorParameters::Qmin] = -1.0;
        generator.parameters[OPF::GeneratorParameters::Qmax] = 1.0;
        generator.parameters[OPF::GeneratorParameters::c1]   = c1;
        generator.parameters[OPF::GeneratorParameters::c2]   = C2;
      }

      static void addGenrou(OPF::SystemModelData<RealT, IdxT>& data, const char* id, IdxT bus, RealT mva)
      {
        auto& genrou                                   = data.genrou.emplace_back();
        genrou.id                                      = id;
        genrou.ports[OPF::GenrouPorts::bus]            = bus;
        genrou.parameters[OPF::GenrouParameters::Ra]   = 0.0;
        genrou.parameters[OPF::GenrouParameters::Xd]   = 1.8;
        genrou.parameters[OPF::GenrouParameters::Xdpp] = 0.2;
        genrou.parameters[OPF::GenrouParameters::Xq]   = 1.7;
        genrou.parameters[OPF::GenrouParameters::Xqpp] = 0.2;
        genrou.parameters[OPF::GenrouParameters::Xl]   = 0.15;
        genrou.parameters[OPF::GenrouParameters::S10]  = 0.1;
        genrou.parameters[OPF::GenrouParameters::S12]  = 0.4;
        genrou.parameters[OPF::GenrouParameters::mva]  = mva;
      }

      /// Governor and exciter of machine `machine` at `bus`, on the signals `signal` and `signal + 1`
      static void addControllers(OPF::SystemModelData<RealT, IdxT>& data,
                                 IdxT                               machine,
                                 const std::string&                 unit,
                                 IdxT                               bus,
                                 RealT                              mva,
                                 IdxT                               signal)
      {
        data.genrou[machine].signals[OPF::GenrouSignals::pmech] = signal;
        data.genrou[machine].signals[OPF::GenrouSignals::efd]   = signal + 1;

        auto& governor                                             = data.tgov1.emplace_back();
        governor.id                                                = unit + "_tgov1";
        governor.signals[OPF::Governor::Tgov1Signals::pmech]       = signal;
        governor.parameters[OPF::Governor::Tgov1Parameters::Trate] = mva;
        governor.parameters[OPF::Governor::Tgov1Parameters::R]     = DROOP;

        auto& exciter                                          = data.ieeet1.emplace_back();
        exciter.id                                             = unit + "_ieeet1";
        exciter.ports[OPF::Exciter::Ieeet1Ports::bus]          = bus;
        exciter.signals[OPF::Exciter::Ieeet1Signals::efd]      = signal + 1;
        exciter.parameters[OPF::Exciter::Ieeet1Parameters::Ka] = KA;
        exciter.parameters[OPF::Exciter::Ieeet1Parameters::Ke] = KE;
      }
    };
  } // namespace Testing
} // namespace GridKit
