#pragma once

#include <array>
#include <cmath>
#include <limits>
#include <string>
#include <utility>
#include <vector>

#include <IpIpoptApplication.hpp>

#include <GridKit/Solver/Optimization/IpoptInterface.hpp>
#include <GridKit/Testing/Testing.hpp>

#include "SystemTestData.hpp"
#include "TestHelpers.hpp"

namespace GridKit
{
  namespace Testing
  {
    class IpoptTests
    {
      using RealT   = double;
      using IdxT    = size_t;
      using SystemT = OPF::SystemModel<RealT, IdxT>;

    public:
      // Ipopt stops with the constraints and the stationarity within its tolerance. They reach 5e-13 and 2e-13,
      // and the marginal prices 8e-13.
      static constexpr RealT kTol = static_cast<RealT>(1.0e-10);

      TestOutcome reference()
      {
        TestStatus success = true;

        SystemT system(SystemTestData::data());
        success *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        success *= optimize(system);
        if (!success)
        {
          return success.report(__func__);
        }

        success *= isEqual(system.getBus(1)->Vi(), ZERO<RealT>, kTol);
        success *= !isEqual(system.getBus(2)->Vi(), ZERO<RealT>, kTol);
        success *= !isEqual(system.getBus(3)->Vi(), ZERO<RealT>, kTol);

        return success.report(__func__);
      }

      TestOutcome solve()
      {
        TestStatus success = true;

        SystemT system(SystemTestData::data());
        success *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        success *= optimize(system);
        if (!success)
        {
          return success.report(__func__);
        }

        const RealT* g = system.g().getData();
        for (const IdxT i : SystemTestData::BALANCE_ROWS)
        {
          success *= isEqual(g[i], ZERO<RealT>, kTol);
        }
        success *= isEqual(g[SystemTestData::FLOW_ROWS[0]], SystemTestData::SMAX * SystemTestData::SMAX, kTol);

        const RealT p1 = system.getGenerator("gen_1")->P();
        const RealT p3 = system.getGenerator("gen_3")->P();

        success *= p1 > p3;
        success *= p3 > ZERO<RealT>;

        return success.report(__func__);
      }

      /// The negative of the active power multiplier of a bus is the marginal
      /// cost of a generator there within its limits
      TestOutcome marginalPrices()
      {
        TestStatus success = true;

        SystemT system(SystemTestData::data());
        success *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        success *= optimize(system);
        if (!success)
        {
          return success.report(__func__);
        }

        const auto price = [&system](IdxT number)
        {
          const auto P = static_cast<size_t>(OPF::BusInternalConstraints::P);
          return -system.getBus(number)->lambda().getData()[P];
        };
        const auto marginalCost = [&system](const char* id, RealT c1)
        { return c1 + TWO<RealT> * SystemTestData::C2 * system.getGenerator(id)->P(); };

        success *= isEqual(price(1), marginalCost("gen_1", SystemTestData::C1_GEN_1), kTol);
        success *= isEqual(price(3), marginalCost("gen_3", SystemTestData::C1_GEN_3), kTol);

        return success.report(__func__);
      }

      /// The multipliers left in the model make the Lagrangian stationary,
      /// \f$\nabla f + J^T \lambda - z_l + z_u = 0\f$
      TestOutcome multipliers()
      {
        TestStatus success = true;

        SystemT system(SystemTestData::data());
        success *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        success *= optimize(system);
        success *= system.evaluateGradient() == 0 && system.evaluateJacobian() == 0;
        if (!success)
        {
          return success.report(__func__);
        }

        std::vector<RealT> stationarity(system.gradient().getData(), system.gradient().getData() + system.size());
        auto*              jacobian = system.getCsrJacobian();
        const IdxT*        row_ptrs = jacobian->getRowData();
        const IdxT*        cols     = jacobian->getColData();
        const RealT*       values   = jacobian->getValues();
        const RealT*       lambda   = system.lambda().getData();
        for (IdxT row = 0; row < jacobian->getNumRows(); ++row)
        {
          for (IdxT k = row_ptrs[row]; k < row_ptrs[row + 1]; ++k)
          {
            stationarity[cols[k]] += values[k] * lambda[row];
          }
        }

        const RealT* z_lower = system.zLower().getData();
        const RealT* z_upper = system.zUpper().getData();
        for (IdxT j = 0; j < system.size(); ++j)
        {
          success *= isEqual(stationarity[j] - z_lower[j] + z_upper[j], ZERO<RealT>, kTol);
        }

        return success.report(__func__);
      }

      /// Two round-rotor machines supply the load from the flat start
      TestOutcome genrou()
      {
        TestStatus success = true;

        SystemT system(SystemTestData::machineData());
        success *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        success *= optimize(system);
        if (!success)
        {
          return success.report(__func__);
        }

        const RealT* g = system.g().getData();
        for (const IdxT i : SystemTestData::BALANCE_ROWS)
        {
          success *= isEqual(g[i], ZERO<RealT>, kTol);
        }

        const auto* bus1     = system.getBus(1);
        const auto* bus3     = system.getBus(3);
        const auto* machine1 = system.getGenrou("1_1_genrou");
        const auto* machine3 = system.getGenrou("3_1_genrou");

        // Without resistance the mechanical power is the power into the bus
        success *= isEqual(machine1->Pm(), bus1->Vr() * machine1->Ir() + bus1->Vi() * machine1->Ii(), kTol);
        success *= isEqual(machine3->Pm(), bus3->Vr() * machine3->Ir() + bus3->Vi() * machine3->Ii(), kTol);

        // The branches have losses, and the larger machine carries more
        success *= machine1->Pm() + machine3->Pm() > SystemTestData::LOAD_P;
        success *= machine1->Pm() > machine3->Pm();
        success *= machine3->Pm() > ZERO<RealT>;
        success *= machine1->Efd() > ZERO<RealT>;
        success *= machine3->Efd() > ZERO<RealT>;

        return success.report(__func__);
      }

      /// Machines with governors and exciters supply the load from the flat start
      TestOutcome controllers()
      {
        TestStatus success = true;

        SystemT system(SystemTestData::controllerData());
        success *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        success *= optimize(system);
        if (!success)
        {
          return success.report(__func__);
        }

        const std::array<std::pair<const char*, IdxT>, 2> units{{{"1_1", 1}, {"3_1", 3}}};
        const std::array<RealT, 2>                        bases{SystemTestData::MVA_GENROU_1, SystemTestData::MVA_GENROU_3};
        for (IdxT k = 0; k < units.size(); ++k)
        {
          const std::string unit     = units[k].first;
          const auto*       bus      = system.getBus(units[k].second);
          const auto*       machine  = system.getGenrou(unit + "_genrou");
          const auto*       governor = system.getTgov1(unit + "_tgov1");
          const auto*       exciter  = system.getIeeet1(unit + "_ieeet1");

          // The valve position is the mechanical power on the turbine base, and the reference is the droop times it
          success *= isEqual(governor->Pv() * bases[k] / SYSTEM_MVA, machine->Pm(), kTol);
          success *= isEqual(governor->Pref(), SystemTestData::DROOP * governor->Pv(), kTol);
          success *= governor->Pv() > ZERO<RealT> && governor->Pv() < ONE<RealT>;

          // Below the saturation knee the regulator output is the slope margin times the field voltage
          success *= isEqual(exciter->Vr(), SystemTestData::KE * machine->Efd(), kTol);
          success *= isEqual(exciter->Vref(), std::hypot(bus->Vr(), bus->Vi()) + exciter->Vr() / SystemTestData::KA, kTol);
        }

        return success.report(__func__);
      }

      /// A valve limit below the unlimited solution moves power to the other machine
      TestOutcome valveLimit()
      {
        TestStatus success = true;

        SystemT unlimited(SystemTestData::controllerData());
        success *= unlimited.allocate() == 0 && unlimited.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        success *= optimize(unlimited);
        if (!success)
        {
          return success.report(__func__);
        }
        success *= unlimited.getTgov1("1_1_tgov1")->Pv() > VALVE_LIMIT;

        auto data                                                       = SystemTestData::controllerData();
        data.tgov1[0].parameters[OPF::Governor::Tgov1Parameters::Pvmax] = VALVE_LIMIT;

        SystemT system(data);
        success *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        success *= optimize(system);
        if (!success)
        {
          return success.report(__func__);
        }

        success *= system.getTgov1("1_1_tgov1")->Pv() <= VALVE_LIMIT;
        success *= system.getGenrou("1_1_genrou")->Pm() < unlimited.getGenrou("1_1_genrou")->Pm();
        success *= system.getGenrou("3_1_genrou")->Pm() > unlimited.getGenrou("3_1_genrou")->Pm();

        return success.report(__func__);
      }

      /// Machines of every class and a converter supply the load from the flat start
      TestOutcome machines()
      {
        TestStatus success = true;

        SystemT system(SystemTestData::mixedData());
        success *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        success *= optimize(system);
        if (!success)
        {
          return success.report(__func__);
        }

        const RealT* g = system.g().getData();
        for (const IdxT i : SystemTestData::BALANCE_ROWS)
        {
          success *= isEqual(g[i], ZERO<RealT>, kTol);
        }

        const auto* bus2      = system.getBus(2);
        const auto* bus3      = system.getBus(3);
        const auto* gensal    = system.getGensal("3_1_gensal");
        const auto* exciter   = system.getSexsPti("3_1_sexspti");
        const auto* classical = system.getGenClassical("2_1_genclassical");
        const auto* converter = system.getRegca("2_2_regca");

        // Without resistance the mechanical power is the power into the bus
        success *= isEqual(gensal->Pm(), bus3->Vr() * gensal->Ir() + bus3->Vi() * gensal->Ii(), kTol);
        success *= isEqual(classical->Pm(), bus2->Vr() * classical->Ir() + bus2->Vi() * classical->Ii(), kTol);

        // The field voltage is the gain times the voltage error, inside its limits
        success *= isEqual(gensal->Efd(), SystemTestData::GAIN * (exciter->Vref() - std::hypot(bus3->Vr(), bus3->Vi())), kTol);
        success *= gensal->Efd() > SystemTestData::EFDMIN && gensal->Efd() < SystemTestData::EFDMAX;

        // The current commands times the voltage magnitude are the powers into the bus
        const RealT v2  = std::hypot(bus2->Vr(), bus2->Vi());
        success        *= isEqual(converter->Ipcmd() * v2, bus2->Vr() * converter->Ir() + bus2->Vi() * converter->Ii(), kTol);
        success        *= isEqual(converter->Iqcmd() * v2, bus2->Vi() * converter->Ir() - bus2->Vr() * converter->Ii(), kTol);

        success *= system.getGenrou("1_1_genrou")->Pm() > ZERO<RealT>;
        success *= gensal->Pm() > ZERO<RealT>;
        success *= classical->Pm() > ZERO<RealT>;
        success *= converter->Ipcmd() > ZERO<RealT>;

        return success.report(__func__);
      }

      /// Every controller class finds its reference from the flat start
      TestOutcome plant()
      {
        TestStatus success = true;

        SystemT system(SystemTestData::plantData());
        success *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        success *= optimize(system);
        if (!success)
        {
          return success.report(__func__);
        }

        const RealT* g = system.g().getData();
        for (const IdxT i : SystemTestData::BALANCE_ROWS)
        {
          success *= isEqual(g[i], ZERO<RealT>, kTol);
        }

        const auto* bus2       = system.getBus(2);
        const auto* gensal     = system.getGensal("3_1_gensal");
        const auto* hydro      = system.getHygov("3_1_hygov");
        const auto* classical  = system.getGenClassical("2_1_genclassical");
        const auto* gas        = system.getGastPti("2_1_gastpti");
        const auto* exciter    = system.getEsdc1a("2_1_esdc1a");
        const auto* converter  = system.getRegca("2_2_regca");
        const auto* electrical = system.getReecb("2_2_reecb");
        const auto* plant      = system.getRepca("2_2_repca");

        const RealT v2 = std::hypot(bus2->Vr(), bus2->Vi());

        // The hydro turbine gives the mechanical power of its gate on the identity curve at unit head
        const RealT hydro_base  = SYSTEM_MVA / SystemTestData::MVA_GENROU_3;
        success                *= isEqual(hydro_base * gensal->Pm(),
                           SystemTestData::TURBINE_GAIN * (hydro->G() - SystemTestData::NO_LOAD_FLOW),
                           kTol);
        success                *= hydro->G() > ZERO<RealT> && hydro->G() < ONE<RealT>;

        // The gas turbine gives its fuel flow, which is its reference
        const RealT bus_2_base  = SYSTEM_MVA / SystemTestData::MVA_BUS_2;
        success                *= isEqual(bus_2_base * classical->Pm(), gas->Xf(), kTol);
        success                *= isEqual(gas->Pref(), gas->Xf(), kTol);

        // The regulator output is the gain times the voltage error, above the high-value gate
        success *= isEqual(exciter->Vr(), SystemTestData::KA * (exciter->Vref() - v2), kTol);
        success *= exciter->Vr() > ZERO<RealT>;

        // The references of the electrical control are the powers of the current commands
        success *= isEqual(electrical->Pref(), bus_2_base * v2 * converter->Ipcmd(), kTol);
        success *= isEqual(electrical->Qext(), v2 * converter->Iqcmd(), kTol);

        // The plant control holds the voltage and the powers of its converter
        success *= isEqual(plant->Vref(), v2, kTol);
        success *= isEqual(plant->Pref(), electrical->Pref(), kTol);
        success *= isEqual(plant->Qref(), bus_2_base * electrical->Qext(), kTol);

        return success.report(__func__);
      }

    private:
      /// System power base of the test data [MVA]
      static constexpr RealT SYSTEM_MVA = 100.0;

      /// Valve position limit below the unlimited solution of the larger machine [p.u.]
      static constexpr RealT VALVE_LIMIT = 0.3;

      static bool optimize(SystemT& system)
      {
        Ipopt::SmartPtr<Ipopt::IpoptApplication> app = IpoptApplicationFactory();
        app->Options()->SetIntegerValue("print_level", 0);
        app->Options()->SetNumericValue("bound_relax_factor", 0.0);
        app->Options()->SetNumericValue("tol", kTol);
        app->Options()->SetNumericValue("constr_viol_tol", kTol);
        if (app->Initialize() != Ipopt::Solve_Succeeded)
        {
          return false;
        }

        Ipopt::SmartPtr<Ipopt::TNLP> problem = new AnalysisManager::SteadyState::IpoptInterface<RealT, IdxT>(&system);
        return app->OptimizeTNLP(problem) == Ipopt::Solve_Succeeded;
      }
    };
  } // namespace Testing
} // namespace GridKit
