#pragma once

#include <array>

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
    };
  } // namespace Testing
} // namespace GridKit
