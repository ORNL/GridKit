#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <numbers>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include <GridKit/AutomaticDifferentiation/DependencyTracking/Variable.hpp>
#include <GridKit/Model/OptimalPowerFlow/Branch/Branch.hpp>
#include <GridKit/Model/OptimalPowerFlow/Bus/Bus.hpp>
#include <GridKit/Model/OptimalPowerFlow/Converter/REGCA/Regca.hpp>
#include <GridKit/Model/OptimalPowerFlow/Exciter/IEEET1/Ieeet1.hpp>
#include <GridKit/Model/OptimalPowerFlow/Exciter/SEXS-PTI/SexsPti.hpp>
#include <GridKit/Model/OptimalPowerFlow/Generator/Generator.hpp>
#include <GridKit/Model/OptimalPowerFlow/Governor/Tgov1/Tgov1.hpp>
#include <GridKit/Model/OptimalPowerFlow/Load/Load.hpp>
#include <GridKit/Model/OptimalPowerFlow/SynchronousMachine/GENROU/Genrou.hpp>
#include <GridKit/Model/OptimalPowerFlow/SynchronousMachine/GENSAL/Gensal.hpp>
#include <GridKit/Model/OptimalPowerFlow/SynchronousMachine/GenClassical/GenClassical.hpp>
#include <GridKit/Model/OptimalPowerFlow/SystemModel.hpp>
#include <GridKit/Testing/Testing.hpp>
#include <GridKit/Utilities/MapFromCsr.hpp>

#include "TestHelpers.hpp"

namespace GridKit
{
  namespace Testing
  {
    namespace OPF = GridKit::OptimalPowerFlow;

    /**
     * @brief Component derivatives against dependency tracking and closed forms
     *
     * Each device is composed ahead of its buses, so its local variables have
     * their global indices.
     */
    class ComponentTests
    {
      using RealT         = double;
      using IdxT          = size_t;
      using VariableT     = DependencyTracking::Variable;
      using DependencyMap = VariableT::DependencyMap;
      using CooBufferT    = OPF::Component<RealT, IdxT>::CooBuffer;
      using BranchT       = OPF::Branch<RealT, IdxT>;

    public:
      // Branch Hessian rows reach 5.2 eps, and 8.2 eps on x86-64-v4 with ASan.
      static constexpr RealT kTol =
          static_cast<RealT>(10.0) * std::numeric_limits<RealT>::epsilon();

      /// Power into each bus at V1 = 1 and V2 = j, from the admittances by hand
      TestOutcome branchPower()
      {
        TestStatus success = true;

        auto branch_owner  = std::make_unique<BranchT>(branchData());
        auto system        = branchSystem(std::move(branch_owner));
        success           *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        setVariables(system, POWER_X);
        success *= system.evaluateConstraints() == 0;
        if (!success)
        {
          return success.report(__func__);
        }

        const RealT* g = system.g().getData();

        // S1 = -3.9 - j3.45 and S2 = -7.6 - j7.3
        success *= isEqual(g[BRANCH_BALANCE_ROWS[0]], -3.9, kTol);
        success *= isEqual(g[BRANCH_BALANCE_ROWS[1]], -3.45, kTol);
        success *= isEqual(g[BRANCH_BALANCE_ROWS[2]], -7.6, kTol);
        success *= isEqual(g[BRANCH_BALANCE_ROWS[3]], -7.3, kTol);
        success *= isEqual(g[BRANCH_FLOW_ROWS[0]], 3.9 * 3.9 + 3.45 * 3.45, kTol);
        success *= isEqual(g[BRANCH_FLOW_ROWS[1]], 7.6 * 7.6 + 7.3 * 7.3, kTol);

        return success.report(__func__);
      }

      /// Enzyme Jacobian entries equal the dependency-tracking derivatives
      TestOutcome branchJacobian()
      {
        TestStatus success = true;

        auto  branch_owner  = std::make_unique<BranchT>(branchData());
        auto& branch        = *branch_owner;
        auto  system        = branchSystem(std::move(branch_owner));
        success            *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        setVariables(system, BRANCH_X);
        success *= branch.evaluateJacobian() == 0;
        if (!success)
        {
          return success.report(__func__);
        }

        auto tracked  = branchSystem(std::make_unique<OPF::Branch<VariableT, IdxT>>(branchData()));
        success      *= tracked.allocate() == 0 && tracked.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        setVariables(tracked, BRANCH_X);
        success *= tracked.evaluateConstraints() == 0;
        if (!success)
        {
          return success.report(__func__);
        }

        const VariableT* g = tracked.g().getData();

        const auto enzyme = rowsOf(sum(branch.jacobianEntries()));
        for (const IdxT row : BRANCH_FLOW_ROWS)
        {
          success *= isEqual(enzyme.at(row), g[row].getDependencies(), kTol);
        }
        for (const IdxT row : BRANCH_BALANCE_ROWS)
        {
          success *= isEqual(enzyme.at(row), g[row].getDependencies(), kTol);
        }
        success *= enzyme.size() == BRANCH_FLOW_ROWS.size() + BRANCH_BALANCE_ROWS.size();
        success *= branch.jacobianEntries().nnz == BRANCH_JACOBIAN_NNZ;

        return success.report(__func__);
      }

      /// Enzyme Hessian entries equal the closed-form Cartesian second derivatives
      TestOutcome branchHessian()
      {
        TestStatus success = true;

        auto  branch_owner  = std::make_unique<BranchT>(branchData());
        auto& branch        = *branch_owner;
        auto  system        = branchSystem(std::move(branch_owner));
        success            *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        setVariables(system, BRANCH_X);
        setMultipliers(system, BRANCH_LAMBDA);
        success *= branch.evaluateHessian(ONE<RealT>) == 0;
        if (!success)
        {
          return success.report(__func__);
        }

        // Balances: P1, Q1, P2, Q2
        EntryMap expected;
        addPowerHessian(expected, 0, BUS1_ADMITTANCE, BRANCH_LAMBDA[BRANCH_BALANCE_ROWS[0]], BRANCH_LAMBDA[BRANCH_BALANCE_ROWS[1]]);
        addPowerHessian(expected, 1, BUS2_ADMITTANCE, BRANCH_LAMBDA[BRANCH_BALANCE_ROWS[2]], BRANCH_LAMBDA[BRANCH_BALANCE_ROWS[3]]);

        // Flows: |S|^2 = P^2 + Q^2 by the chain rule over tracked gradients
        auto tracked  = branchSystem(std::make_unique<OPF::Branch<VariableT, IdxT>>(branchData()));
        success      *= tracked.allocate() == 0 && tracked.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        setVariables(tracked, BRANCH_X);
        success *= tracked.evaluateConstraints() == 0;
        if (!success)
        {
          return success.report(__func__);
        }

        const VariableT* g = tracked.g().getData();
        for (IdxT port = 0; port < 2; ++port)
        {
          const RealT     weight = TWO<RealT> * BRANCH_LAMBDA[BRANCH_FLOW_ROWS[port]];
          const VariableT p      = g[BRANCH_BALANCE_ROWS[2 * port]];
          const VariableT q      = g[BRANCH_BALANCE_ROWS[1 + 2 * port]];
          addOuterProduct(expected, p.getDependencies(), weight);
          addOuterProduct(expected, q.getDependencies(), weight);
        }
        const RealT weight1 = TWO<RealT> * BRANCH_LAMBDA[BRANCH_FLOW_ROWS[0]];
        const RealT weight2 = TWO<RealT> * BRANCH_LAMBDA[BRANCH_FLOW_ROWS[1]];
        addPowerHessian(expected, 0, BUS1_ADMITTANCE, weight1 * g[BRANCH_BALANCE_ROWS[0]].getValue(), weight1 * g[BRANCH_BALANCE_ROWS[1]].getValue());
        addPowerHessian(expected, 1, BUS2_ADMITTANCE, weight2 * g[BRANCH_BALANCE_ROWS[2]].getValue(), weight2 * g[BRANCH_BALANCE_ROWS[3]].getValue());

        success *= matches(sum(branch.hessianEntries()), expected, kTol);
        success *= branch.hessianEntries().nnz == BRANCH_HESSIAN_NNZ;

        return success.report(__func__);
      }

      /// Entry counts are structural, so an out-of-service branch at a flat
      /// start with zero multipliers has the same entries, all zero
      TestOutcome branchPattern()
      {
        TestStatus success = true;

        auto  active_owner   = std::make_unique<BranchT>(branchData());
        auto& active_branch  = *active_owner;
        auto  active         = branchSystem(std::move(active_owner));
        success             *= active.allocate() == 0 && active.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        setVariables(active, BRANCH_X);
        setMultipliers(active, BRANCH_LAMBDA);
        success *= active_branch.evaluateJacobian() == 0;
        success *= active_branch.evaluateHessian(ONE<RealT>) == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        auto data                                          = branchData();
        data.parameters[OPF::BranchParameters::in_service] = false;

        auto  branch_owner  = std::make_unique<BranchT>(data);
        auto& branch        = *branch_owner;
        auto  system        = branchSystem(std::move(branch_owner));
        success            *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        // The multipliers start at zero
        setVariables(system, FLAT_START);

        success *= branch.evaluateJacobian() == 0;
        success *= branch.evaluateHessian(ONE<RealT>) == 0;
        if (!success)
        {
          return success.report(__func__);
        }

        success *= pattern(branch.jacobianEntries()) == pattern(active_branch.jacobianEntries());
        success *= pattern(branch.hessianEntries()) == pattern(active_branch.hessianEntries());
        success *= branch.jacobianEntries().nnz == BRANCH_JACOBIAN_NNZ;
        success *= branch.hessianEntries().nnz == BRANCH_HESSIAN_NNZ;
        for (const RealT value : values(branch.jacobianEntries()))
        {
          success *= isEqual(value, ZERO<RealT>);
        }
        for (const RealT value : values(branch.hessianEntries()))
        {
          success *= isEqual(value, ZERO<RealT>);
        }

        return success.report(__func__);
      }

      /// Generator cost, bounds, and derivatives in closed form
      TestOutcome generator()
      {
        TestStatus success = true;

        auto  bus_owner        = std::make_unique<OPF::Bus<RealT, IdxT>>(busData(1));
        auto& bus              = *bus_owner;
        auto  generator_owner  = std::make_unique<OPF::Generator<RealT, IdxT>>(generatorData());
        auto& generator        = *generator_owner;
        success               *= generator.connect(0, bus) == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        auto system  = makeSystem<RealT>(std::move(generator_owner), std::move(bus_owner));
        success     *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        const RealT* x = system.x().getData();

        setVariables(system, GENERATOR_X);
        success *= system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        success *= isEqual(x[0], ZERO<RealT>) && isEqual(x[1], ZERO<RealT>);

        const RealT* lower = system.xLower().getData();
        const RealT* upper = system.xUpper().getData();

        success *= isEqual(lower[0], PMIN) && isEqual(upper[0], PMAX);
        success *= isEqual(lower[1], QMIN) && isEqual(upper[1], QMAX);

        setVariables(system, GENERATOR_X);
        const RealT p = GENERATOR_X[0];

        success *= generator.evaluateObjective() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        success *= isEqual(generator.f(), C0 + C1 * p + C2 * p * p);

        success *= system.evaluateGradient() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        success *= isEqual(system.gradient().getData()[0], C1 + TWO<RealT> * C2 * p);

        success *= generator.evaluateJacobian() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        success *= matches(sum(generator.jacobianEntries()), EntryMap{{{0, 0}, ONE<RealT>}, {{1, 1}, ONE<RealT>}}, kTol);

        const std::vector<RealT> lambda(system.sizeConstraints(), ONE<RealT>);
        setMultipliers(system, lambda);
        success *= generator.evaluateHessian(SIGMA) == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        success *= matches(sum(generator.hessianEntries()), EntryMap{{{0, 0}, TWO<RealT> * C2 * SIGMA}}, kTol);

        return success.report(__func__);
      }

      /// An out-of-service generator is fixed at zero with no cost and the same entries
      TestOutcome outOfServiceGenerator()
      {
        TestStatus success = true;

        auto data                                             = generatorData();
        data.parameters[OPF::GeneratorParameters::in_service] = false;

        auto  bus_owner        = std::make_unique<OPF::Bus<RealT, IdxT>>(busData(1));
        auto& bus              = *bus_owner;
        auto  generator_owner  = std::make_unique<OPF::Generator<RealT, IdxT>>(data);
        auto& generator        = *generator_owner;
        success               *= generator.connect(0, bus) == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        auto system  = makeSystem<RealT>(std::move(generator_owner), std::move(bus_owner));
        success     *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }

        const RealT* lower = system.xLower().getData();
        const RealT* upper = system.xUpper().getData();

        success *= isEqual(lower[0], ZERO<RealT>) && isEqual(upper[0], ZERO<RealT>);
        success *= isEqual(lower[1], ZERO<RealT>) && isEqual(upper[1], ZERO<RealT>);

        setVariables(system, GENERATOR_X);
        success *= generator.evaluateObjective() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        success *= isEqual(generator.f(), ZERO<RealT>);

        success *= generator.evaluateJacobian() == 0;
        success *= generator.evaluateHessian(ONE<RealT>) == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        success *= generator.jacobianEntries().nnz == 2;
        success *= generator.hessianEntries().nnz == 1;

        return success.report(__func__);
      }

      /// Round-rotor machine equations, limit, loading, and power into the bus at round numbers
      TestOutcome genrou()
      {
        TestStatus success = true;

        auto system  = genrouSystem<RealT>(genrouData());
        success     *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        const RealT* x     = system.x().getData();
        const RealT* lower = system.gLower().getData();
        const RealT* upper = system.gUpper().getData();

        success *= isEqual(x[GENROU_EFD], ONE<RealT>);
        for (const IdxT row : GENROU_EQUATION_ROWS)
        {
          success *= isEqual(lower[row], ZERO<RealT>) && isEqual(upper[row], ZERO<RealT>);
        }
        success *= lower[GENROU_LIMIT_ROW] == -OPF::UNBOUNDED<RealT> && isEqual(upper[GENROU_LIMIT_ROW], ONE<RealT>);

        setVariables(system, GENROU_X);
        success *= system.evaluateConstraints() == 0 && system.evaluateObjective() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        const RealT* g = system.g().getData();

        // Air-gap power 2 (0.5) = 1 against 0.9, and field voltage |1 + j 1.5 (0.5)| = 1.25 against 1
        success *= isEqual(g[GENROU_EQUATION_ROWS[0]], 0.1, kTol);
        success *= isEqual(g[GENROU_EQUATION_ROWS[1]], 0.25, kTol);
        success *= isEqual(g[GENROU_EQUATION_ROWS[2]], 0.0, kTol);
        success *= isEqual(g[GENROU_LIMIT_ROW], 0.25, kTol);
        success *= isEqual(g[GENROU_BALANCE_ROWS[0]], 1.0, kTol);
        success *= isEqual(g[GENROU_BALANCE_ROWS[1]], 0.0, kTol);
        success *= isEqual(system.f(), 0.5, kTol);

        return success.report(__func__);
      }

      /// At no load the saturation is `S10` and the field voltage is one plus `S10`
      TestOutcome genrouSaturation()
      {
        TestStatus success = true;

        auto system  = genrouSystem<RealT>(saturatedGenrouData());
        success     *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        setVariables(system, GENROU_NO_LOAD);
        success *= system.evaluateConstraints() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        const RealT* g = system.g().getData();

        for (const IdxT row : GENROU_EQUATION_ROWS)
        {
          success *= isEqual(g[row], ZERO<RealT>, kTol);
        }

        return success.report(__func__);
      }

      /// Enzyme Jacobian entries equal the dependency-tracking derivatives
      TestOutcome genrouJacobian()
      {
        TestStatus success = true;

        auto system   = genrouSystem<RealT>(saturatedGenrouData());
        auto tracked  = genrouSystem<VariableT>(saturatedGenrouData());
        success      *= system.allocate() == 0 && system.initialize() == 0;
        success      *= tracked.allocate() == 0 && tracked.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        setVariables(system, GENROU_POINT);
        setVariables(tracked, GENROU_POINT);
        success *= system.evaluateJacobian() == 0;
        success *= tracked.evaluateJacobian() == 0;
        if (!success)
        {
          return success.report(__func__);
        }

        const auto actual   = MapFromCsr(system.getCsrJacobian());
        const auto expected = MapFromCsr(tracked.getCsrJacobian());
        for (IdxT row = 0; row < system.sizeConstraints(); ++row)
        {
          success *= isEqual(actual.at(row), expected.at(row), kTol);
        }

        return success.report(__func__);
      }

      /// Enzyme Hessian entries of the loading, the limit, and the powers equal the closed forms
      TestOutcome genrouHessian()
      {
        TestStatus success = true;

        auto  bus_owner    = std::make_unique<OPF::Bus<RealT, IdxT>>(busData(1));
        auto  genrou_owner = std::make_unique<OPF::Genrou<RealT, IdxT>>(saturatedGenrouData());
        auto& genrou       = *genrou_owner;
        genrou.setSystemBase(VA_BASE);
        success *= genrou.connect(0, *bus_owner) == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        auto system  = makeSystem<RealT>(std::move(genrou_owner), std::move(bus_owner));
        success     *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        setVariables(system, GENROU_POINT);
        setMultipliers(system, GENROU_LAMBDA);
        success *= genrou.evaluateHessian(SIGMA) == 0;
        if (!success)
        {
          return success.report(__func__);
        }

        const RealT base       = MVA * MEGA<RealT> / VA_BASE;
        const RealT mechanical = GENROU_LAMBDA[GENROU_EQUATION_ROWS[0]];
        const RealT limit      = GENROU_LAMBDA[GENROU_LIMIT_ROW];
        const RealT active     = GENROU_LAMBDA[GENROU_BALANCE_ROWS[0]];
        const RealT reactive   = GENROU_LAMBDA[GENROU_BALANCE_ROWS[1]];

        // The field and saturation equations have zero multipliers and keep their entries
        const RealT    square = TWO<RealT> * (base * (SIGMA + mechanical * RA) + limit);
        const EntryMap expected{{{GENROU_IR, GENROU_IR}, square},
                                {{GENROU_II, GENROU_IR}, ZERO<RealT>},
                                {{GENROU_II, GENROU_II}, square},
                                {{GENROU_KSAT, GENROU_IR}, ZERO<RealT>},
                                {{GENROU_KSAT, GENROU_II}, ZERO<RealT>},
                                {{GENROU_KSAT, GENROU_KSAT}, ZERO<RealT>},
                                {{GENROU_VR, GENROU_IR}, base * (mechanical + active)},
                                {{GENROU_VR, GENROU_II}, -base * reactive},
                                {{GENROU_VR, GENROU_KSAT}, ZERO<RealT>},
                                {{GENROU_VR, GENROU_VR}, ZERO<RealT>},
                                {{GENROU_VI, GENROU_IR}, base * reactive},
                                {{GENROU_VI, GENROU_II}, base * (mechanical + active)},
                                {{GENROU_VI, GENROU_KSAT}, ZERO<RealT>},
                                {{GENROU_VI, GENROU_VR}, ZERO<RealT>},
                                {{GENROU_VI, GENROU_VI}, ZERO<RealT>}};

        success *= matches(sum(genrou.hessianEntries()), expected, kTol);
        success *= genrou.hessianEntries().nnz == GENROU_HESSIAN_NNZ;

        return success.report(__func__);
      }

      /// An out-of-service machine has zero current and loading and the same entries
      TestOutcome outOfServiceGenrou()
      {
        TestStatus success = true;

        auto data                                          = saturatedGenrouData();
        data.parameters[OPF::GenrouParameters::in_service] = false;

        auto  bus_owner    = std::make_unique<OPF::Bus<RealT, IdxT>>(busData(1));
        auto  genrou_owner = std::make_unique<OPF::Genrou<RealT, IdxT>>(data);
        auto& genrou       = *genrou_owner;
        genrou.setSystemBase(VA_BASE);
        success *= genrou.connect(0, *bus_owner) == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        auto system  = makeSystem<RealT>(std::move(genrou_owner), std::move(bus_owner));
        success     *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }

        const RealT* lower = system.xLower().getData();
        const RealT* upper = system.xUpper().getData();

        success *= isEqual(lower[GENROU_IR], ZERO<RealT>) && isEqual(upper[GENROU_IR], ZERO<RealT>);
        success *= isEqual(lower[GENROU_II], ZERO<RealT>) && isEqual(upper[GENROU_II], ZERO<RealT>);

        setVariables(system, GENROU_POINT);
        success *= genrou.evaluateObjective() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        success *= isEqual(genrou.f(), ZERO<RealT>);

        success *= genrou.evaluateJacobian() == 0;
        success *= genrou.evaluateHessian(ONE<RealT>) == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        success *= genrou.jacobianEntries().nnz == GENROU_JACOBIAN_NNZ;
        success *= genrou.hessianEntries().nnz == GENROU_HESSIAN_NNZ;

        return success.report(__func__);
      }

      /// The machine base is positive and real, and the service status is a boolean
      TestOutcome genrouConfiguration()
      {
        TestStatus                   success = true;
        OPF::GenrouData<RealT, IdxT> data;
        success *= OPF::Genrou<RealT, IdxT>(data).verify().passed();

        data.parameters  = {{OPF::GenrouParameters::mva, ZERO<RealT>}};
        success         *= configurationRejected([&]()
                                         { return OPF::Genrou<RealT, IdxT>(data).verify(); });

        data.parameters  = {{OPF::GenrouParameters::mva, true}};
        success         *= configurationRejected([&]()
                                         { return OPF::Genrou<RealT, IdxT>(data).verify(); });

        data.parameters  = {{OPF::GenrouParameters::in_service, IdxT{1}}};
        success         *= configurationRejected([&]()
                                         { return OPF::Genrou<RealT, IdxT>(data).verify(); });

        return success.report(__func__);
      }

      /// Governor equations and valve limits at round numbers
      TestOutcome tgov1()
      {
        TestStatus success = true;

        auto system  = tgov1System<RealT>();
        success     *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }

        success *= isEqual(system.xLower().getData()[TGOV1_PV], PVMIN);
        success *= isEqual(system.xUpper().getData()[TGOV1_PV], PVMAX);

        setVariables(system, TGOV1_X);
        success *= system.evaluateConstraints() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        const RealT* g = system.g().getData();

        // Reference 0.03 over droop 0.05 is 0.6 against a valve at 0.4, and
        // mechanical power 1 on the system base is 0.5 on the turbine base
        success *= isEqual(g[TGOV1_ROWS[0]], 0.2, kTol);
        success *= isEqual(g[TGOV1_ROWS[1]], -0.1, kTol);

        return success.report(__func__);
      }

      /// Enzyme Jacobian entries equal the dependency-tracking derivatives
      TestOutcome tgov1Jacobian()
      {
        TestStatus success = true;

        auto system   = tgov1System<RealT>();
        auto tracked  = tgov1System<VariableT>();
        success      *= system.allocate() == 0 && system.initialize() == 0;
        success      *= tracked.allocate() == 0 && tracked.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        setVariables(system, TGOV1_X);
        setVariables(tracked, TGOV1_X);
        success *= system.evaluateJacobian() == 0;
        success *= tracked.evaluateJacobian() == 0;
        if (!success)
        {
          return success.report(__func__);
        }

        const auto actual   = MapFromCsr(system.getCsrJacobian());
        const auto expected = MapFromCsr(tracked.getCsrJacobian());
        for (const IdxT row : TGOV1_ROWS)
        {
          success *= isEqual(actual.at(row), expected.at(row), kTol);
        }

        return success.report(__func__);
      }

      /// The turbine base is positive, the droop is nonzero, and the valve limits are ordered
      TestOutcome tgov1Configuration()
      {
        using Parameter = OPF::Governor::Tgov1Parameters;

        TestStatus                            success = true;
        OPF::Governor::Tgov1Data<RealT, IdxT> data;
        success *= OPF::Governor::Tgov1<RealT, IdxT>(data).verify().passed();

        data.parameters  = {{Parameter::Trate, ZERO<RealT>}};
        success         *= configurationRejected([&]()
                                         { return OPF::Governor::Tgov1<RealT, IdxT>(data).verify(); });

        data.parameters  = {{Parameter::R, ZERO<RealT>}};
        success         *= configurationRejected([&]()
                                         { return OPF::Governor::Tgov1<RealT, IdxT>(data).verify(); });

        data.parameters  = {{Parameter::Pvmin, PVMAX}, {Parameter::Pvmax, PVMIN}};
        success         *= configurationRejected([&]()
                                         { return OPF::Governor::Tgov1<RealT, IdxT>(data).verify(); });

        return success.report(__func__);
      }

      /// Exciter equations and regulator limits at round numbers: saturation
      /// coefficients 1 and 0.5, and a bus voltage of magnitude one
      TestOutcome ieeet1()
      {
        TestStatus success = true;

        auto system  = ieeet1System<RealT>(ieeet1Data());
        success     *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        const RealT* x     = system.x().getData();
        const RealT* lower = system.xLower().getData();
        const RealT* upper = system.xUpper().getData();

        success *= isEqual(x[IEEET1_KE], KE) && isEqual(x[IEEET1_VREF], ONE<RealT>);
        success *= isEqual(lower[IEEET1_VREG], VRMIN) && isEqual(upper[IEEET1_VREG], VRMAX);
        success *= isEqual(lower[IEEET1_KE], KE) && isEqual(upper[IEEET1_KE], KE);

        setVariables(system, IEEET1_X);
        success *= system.evaluateConstraints() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        const RealT* g = system.g().getData();

        // -1.4 + 50 (1.05 - 1), 1.4 - 0.3 - 0.5 (2), and -0.3 + 0.5 (2 - 1)^2
        success *= isEqual(g[IEEET1_ROWS[0]], 1.1, kTol);
        success *= isEqual(g[IEEET1_ROWS[1]], 0.1, kTol);
        success *= isEqual(g[IEEET1_ROWS[2]], 0.2, kTol);

        return success.report(__func__);
      }

      /// A zero `Ke` gives the regulator output and leaves the slope margin to the solve
      TestOutcome ieeet1AutomaticKe()
      {
        TestStatus success = true;

        auto data                                           = ieeet1Data();
        data.parameters[OPF::Exciter::Ieeet1Parameters::Ke] = ZERO<RealT>;

        auto system  = ieeet1System<RealT>(data);
        success     *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        const RealT* lower = system.xLower().getData();
        const RealT* upper = system.xUpper().getData();

        success *= isEqual(lower[IEEET1_VREG], 0.1 * VRMAX) && isEqual(upper[IEEET1_VREG], 0.1 * VRMAX);
        success *= lower[IEEET1_KE] == -OPF::UNBOUNDED<RealT> && upper[IEEET1_KE] == OPF::UNBOUNDED<RealT>;

        return success.report(__func__);
      }

      /// Enzyme Jacobian entries equal the dependency-tracking derivatives
      TestOutcome ieeet1Jacobian()
      {
        TestStatus success = true;

        auto system   = ieeet1System<RealT>(ieeet1Data());
        auto tracked  = ieeet1System<VariableT>(ieeet1Data());
        success      *= system.allocate() == 0 && system.initialize() == 0;
        success      *= tracked.allocate() == 0 && tracked.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        setVariables(system, IEEET1_X);
        setVariables(tracked, IEEET1_X);
        success *= system.evaluateJacobian() == 0;
        success *= tracked.evaluateJacobian() == 0;
        if (!success)
        {
          return success.report(__func__);
        }

        const auto actual   = MapFromCsr(system.getCsrJacobian());
        const auto expected = MapFromCsr(tracked.getCsrJacobian());
        for (const IdxT row : IEEET1_ROWS)
        {
          success *= isEqual(actual.at(row), expected.at(row), kTol);
        }

        return success.report(__func__);
      }

      /// Enzyme Hessian entries equal the closed-form second derivatives
      TestOutcome ieeet1Hessian()
      {
        TestStatus success = true;

        auto  bus      = std::make_unique<OPF::Bus<RealT, IdxT>>(busData(1));
        auto  genrou   = std::make_unique<OPF::Genrou<RealT, IdxT>>(genrouData());
        auto  owner    = std::make_unique<OPF::Exciter::Ieeet1<RealT, IdxT>>(ieeet1Data());
        auto& exciter  = *owner;
        success       *= genrou->connect(0, *bus) == 0;
        success       *= exciter.connect(0, *bus) == 0;
        success       *= exciter.connect(1, *genrou, {GENROU_EFD, 0}) == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        auto system  = makeSystem<RealT>(std::move(owner), std::move(genrou), std::move(bus));
        success     *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        setVariables(system, IEEET1_X);
        setMultipliers(system, IEEET1_LAMBDA);
        success *= exciter.evaluateHessian(ONE<RealT>) == 0;
        if (!success)
        {
          return success.report(__func__);
        }

        const RealT regulator  = IEEET1_LAMBDA[IEEET1_ROWS[0]];
        const RealT excitation = IEEET1_LAMBDA[IEEET1_ROWS[1]];
        const RealT saturation = IEEET1_LAMBDA[IEEET1_ROWS[2]];

        // The voltage 0.6 + j 0.8 has magnitude one, and the field voltage is one above the knee
        const RealT    vr = IEEET1_X[IEEET1_BUS_VR];
        const RealT    vi = IEEET1_X[IEEET1_BUS_VI];
        const EntryMap expected{{{IEEET1_EFD, IEEET1_KE}, -excitation},
                                {{IEEET1_EFD, IEEET1_EFD}, TWO<RealT> * saturation * SB},
                                {{IEEET1_BUS_VR, IEEET1_BUS_VR}, -regulator * KA * vi * vi},
                                {{IEEET1_BUS_VI, IEEET1_BUS_VR}, regulator * KA * vr * vi},
                                {{IEEET1_BUS_VI, IEEET1_BUS_VI}, -regulator * KA * vr * vr}};

        success *= matches(sum(exciter.hessianEntries()), expected, kTol);

        return success.report(__func__);
      }

      /// The gain is positive, the regulator limits are ordered, and the saturation points are ordered
      TestOutcome ieeet1Configuration()
      {
        using Parameter = OPF::Exciter::Ieeet1Parameters;

        TestStatus                            success = true;
        OPF::Exciter::Ieeet1Data<RealT, IdxT> data;
        success *= OPF::Exciter::Ieeet1<RealT, IdxT>(data).verify().passed();

        data.parameters  = {{Parameter::Ka, ZERO<RealT>}};
        success         *= configurationRejected([&]()
                                         { return OPF::Exciter::Ieeet1<RealT, IdxT>(data).verify(); });

        data.parameters  = {{Parameter::Vrmin, VRMAX}, {Parameter::Vrmax, VRMIN}};
        success         *= configurationRejected([&]()
                                         { return OPF::Exciter::Ieeet1<RealT, IdxT>(data).verify(); });

        data.parameters  = {{Parameter::E1, 2.0}, {Parameter::E2, 1.0}, {Parameter::Se1, 0.0}, {Parameter::Se2, 0.25}};
        success         *= configurationRejected([&]()
                                         { return OPF::Exciter::Ieeet1<RealT, IdxT>(data).verify(); });

        return success.report(__func__);
      }

      /// Salient-pole machine equations, limit, loading, and power into the bus at round numbers
      TestOutcome gensal()
      {
        TestStatus success = true;

        auto system  = machineSystem<RealT, OPF::Gensal<RealT, IdxT>>(gensalData());
        success     *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        const RealT* x     = system.x().getData();
        const RealT* lower = system.gLower().getData();
        const RealT* upper = system.gUpper().getData();

        success *= isEqual(x[GENROU_EFD], ONE<RealT>);
        for (const IdxT row : GENROU_EQUATION_ROWS)
        {
          success *= isEqual(lower[row], ZERO<RealT>) && isEqual(upper[row], ZERO<RealT>);
        }
        success *= lower[GENROU_LIMIT_ROW] == -OPF::UNBOUNDED<RealT> && isEqual(upper[GENROU_LIMIT_ROW], ONE<RealT>);

        setVariables(system, GENROU_X);
        success *= system.evaluateConstraints() == 0 && system.evaluateObjective() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        const RealT* g = system.g().getData();

        // Air-gap power 2 (0.5) = 1 against 0.9; |1 + j 1.5 (0.5)| = 1.25, so the d-axis current is 0.3,
        // the transient flux 1.25 - 0.3 = 0.95, and the field voltage 0.95 + 2 (0.3) = 1.55 against 1
        success *= isEqual(g[GENROU_EQUATION_ROWS[0]], 0.1, kTol);
        success *= isEqual(g[GENROU_EQUATION_ROWS[1]], 0.55, kTol);
        success *= isEqual(g[GENROU_EQUATION_ROWS[2]], 0.0, kTol);
        success *= isEqual(g[GENROU_LIMIT_ROW], 0.25, kTol);
        success *= isEqual(g[GENROU_BALANCE_ROWS[0]], 1.0, kTol);
        success *= isEqual(g[GENROU_BALANCE_ROWS[1]], 0.0, kTol);
        success *= isEqual(system.f(), 0.5, kTol);

        return success.report(__func__);
      }

      /// At no load the saturation is `S10` and the field voltage is one plus `S10`
      TestOutcome gensalSaturation()
      {
        TestStatus success = true;

        auto system  = machineSystem<RealT, OPF::Gensal<RealT, IdxT>>(saturatedGensalData());
        success     *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        setVariables(system, GENROU_NO_LOAD);
        success *= system.evaluateConstraints() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        const RealT* g = system.g().getData();

        for (const IdxT row : GENROU_EQUATION_ROWS)
        {
          success *= isEqual(g[row], ZERO<RealT>, kTol);
        }

        return success.report(__func__);
      }

      /// Enzyme Jacobian entries equal the dependency-tracking derivatives
      TestOutcome gensalJacobian()
      {
        TestStatus success = true;

        auto system   = machineSystem<RealT, OPF::Gensal<RealT, IdxT>>(saturatedGensalData());
        auto tracked  = machineSystem<VariableT, OPF::Gensal<VariableT, IdxT>>(saturatedGensalData());
        success      *= jacobiansMatch(system, tracked, GENROU_POINT);

        return success.report(__func__);
      }

      /// Enzyme Hessian entries of the loading, the limit, and the powers equal the closed forms
      TestOutcome gensalHessian()
      {
        TestStatus success = true;

        auto  bus_owner    = std::make_unique<OPF::Bus<RealT, IdxT>>(busData(1));
        auto  gensal_owner = std::make_unique<OPF::Gensal<RealT, IdxT>>(saturatedGensalData());
        auto& gensal       = *gensal_owner;
        gensal.setSystemBase(VA_BASE);
        success *= gensal.connect(0, *bus_owner) == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        auto system  = makeSystem<RealT>(std::move(gensal_owner), std::move(bus_owner));
        success     *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        setVariables(system, GENROU_POINT);
        setMultipliers(system, GENROU_LAMBDA);
        success *= gensal.evaluateHessian(SIGMA) == 0;
        if (!success)
        {
          return success.report(__func__);
        }

        // The field and saturation equations have zero multipliers and keep their entries
        EntryMap expected = machineHessian(GENROU_VR, GENROU_VI);
        for (const IdxT variable : {GENROU_IR, GENROU_II})
        {
          expected[{GENROU_KSAT, variable}] = ZERO<RealT>;
        }
        for (const IdxT variable : {GENROU_VR, GENROU_VI})
        {
          expected[{variable, GENROU_KSAT}] = ZERO<RealT>;
        }

        success *= matches(sum(gensal.hessianEntries()), expected, kTol);

        return success.report(__func__);
      }

      /// An out-of-service machine has zero current and loading and the same entries
      TestOutcome outOfServiceGensal()
      {
        TestStatus success = true;

        auto data                                          = saturatedGensalData();
        data.parameters[OPF::GensalParameters::in_service] = false;

        success *= outOfService<OPF::Gensal<RealT, IdxT>>(data, saturatedGensalData(), GENROU_POINT);

        return success.report(__func__);
      }

      /// The machine base is positive and real, and the service status is a boolean
      TestOutcome gensalConfiguration()
      {
        TestStatus                   success = true;
        OPF::GensalData<RealT, IdxT> data;
        success *= OPF::Gensal<RealT, IdxT>(data).verify().passed();

        data.parameters  = {{OPF::GensalParameters::mva, ZERO<RealT>}};
        success         *= configurationRejected([&]()
                                         { return OPF::Gensal<RealT, IdxT>(data).verify(); });

        data.parameters  = {{OPF::GensalParameters::in_service, IdxT{1}}};
        success         *= configurationRejected([&]()
                                         { return OPF::Gensal<RealT, IdxT>(data).verify(); });

        return success.report(__func__);
      }

      /// Classical machine equations, limit, loading, and power into the bus at round numbers
      TestOutcome genClassical()
      {
        TestStatus success = true;

        auto system  = machineSystem<RealT, OPF::GenClassical<RealT, IdxT>>(genClassicalData());
        success     *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        success *= isEqual(system.x().getData()[GENROU_EFD], ONE<RealT>);
        success *= isEqual(system.gUpper().getData()[GENCLASSICAL_LIMIT_ROW], ONE<RealT>);

        setVariables(system, GENCLASSICAL_X);
        success *= system.evaluateConstraints() == 0 && system.evaluateObjective() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        const RealT* g = system.g().getData();

        // Air-gap power 2 (0.5) = 1 against 0.9, and field voltage |1 + j 1.5 (0.5)| = 1.25 against 1
        success *= isEqual(g[GENCLASSICAL_EQUATION_ROWS[0]], 0.1, kTol);
        success *= isEqual(g[GENCLASSICAL_EQUATION_ROWS[1]], 0.25, kTol);
        success *= isEqual(g[GENCLASSICAL_LIMIT_ROW], 0.25, kTol);
        success *= isEqual(g[GENCLASSICAL_BALANCE_ROWS[0]], 1.0, kTol);
        success *= isEqual(g[GENCLASSICAL_BALANCE_ROWS[1]], 0.0, kTol);
        success *= isEqual(system.f(), 0.5, kTol);

        return success.report(__func__);
      }

      /// Enzyme Jacobian entries equal the dependency-tracking derivatives
      TestOutcome genClassicalJacobian()
      {
        TestStatus success = true;

        auto system   = machineSystem<RealT, OPF::GenClassical<RealT, IdxT>>(resistiveGenClassicalData());
        auto tracked  = machineSystem<VariableT, OPF::GenClassical<VariableT, IdxT>>(resistiveGenClassicalData());
        success      *= jacobiansMatch(system, tracked, GENCLASSICAL_POINT);

        return success.report(__func__);
      }

      /// Enzyme Hessian entries of the loading, the limit, and the powers equal the closed forms
      TestOutcome genClassicalHessian()
      {
        TestStatus success = true;

        auto  bus_owner     = std::make_unique<OPF::Bus<RealT, IdxT>>(busData(1));
        auto  machine_owner = std::make_unique<OPF::GenClassical<RealT, IdxT>>(resistiveGenClassicalData());
        auto& machine       = *machine_owner;
        machine.setSystemBase(VA_BASE);
        success *= machine.connect(0, *bus_owner) == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        auto system  = makeSystem<RealT>(std::move(machine_owner), std::move(bus_owner));
        success     *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        setVariables(system, GENCLASSICAL_POINT);
        setMultipliers(system, GENCLASSICAL_LAMBDA);
        success *= machine.evaluateHessian(SIGMA) == 0;
        if (!success)
        {
          return success.report(__func__);
        }

        // The field equation has a zero multiplier and keeps its entries
        success *= matches(sum(machine.hessianEntries()), machineHessian(GENCLASSICAL_VR, GENCLASSICAL_VI), kTol);

        return success.report(__func__);
      }

      /// An out-of-service machine has zero current and loading and the same entries
      TestOutcome outOfServiceGenClassical()
      {
        TestStatus success = true;

        auto data                                                = resistiveGenClassicalData();
        data.parameters[OPF::GenClassicalParameters::in_service] = false;

        success *= outOfService<OPF::GenClassical<RealT, IdxT>>(data, resistiveGenClassicalData(), GENCLASSICAL_POINT);

        return success.report(__func__);
      }

      /// The machine base is positive and real, and the service status is a boolean
      TestOutcome genClassicalConfiguration()
      {
        TestStatus                         success = true;
        OPF::GenClassicalData<RealT, IdxT> data;
        success *= OPF::GenClassical<RealT, IdxT>(data).verify().passed();

        data.parameters  = {{OPF::GenClassicalParameters::mva, ZERO<RealT>}};
        success         *= configurationRejected([&]()
                                         { return OPF::GenClassical<RealT, IdxT>(data).verify(); });

        data.parameters  = {{OPF::GenClassicalParameters::in_service, IdxT{1}}};
        success         *= configurationRejected([&]()
                                         { return OPF::GenClassical<RealT, IdxT>(data).verify(); });

        return success.report(__func__);
      }

      /// Converter equations, loading, and power into the bus at round numbers: a bus voltage of magnitude one
      TestOutcome regca()
      {
        TestStatus success = true;

        auto system  = machineSystem<RealT, OPF::Converter::Regca<RealT, IdxT>>(regcaData());
        success     *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        success *= isEqual(system.x().getData()[REGCA_VT], ONE<RealT>);

        setVariables(system, REGCA_X);
        success *= system.evaluateConstraints() == 0 && system.evaluateObjective() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        const RealT* g = system.g().getData();

        // -0.81 + 1; -0.5 + 2 (0.6) (0.5); -0.7 + 2 (0.8) (0.5); -0.9 (0.4) + 0.5; -0.9 (0.6) + 0.7
        success *= isEqual(g[REGCA_EQUATION_ROWS[0]], 0.19, kTol);
        success *= isEqual(g[REGCA_EQUATION_ROWS[1]], 0.1, kTol);
        success *= isEqual(g[REGCA_EQUATION_ROWS[2]], 0.1, kTol);
        success *= isEqual(g[REGCA_EQUATION_ROWS[3]], 0.14, kTol);
        success *= isEqual(g[REGCA_EQUATION_ROWS[4]], 0.16, kTol);
        success *= isEqual(g[REGCA_LIMIT_ROW], 0.25, kTol);
        success *= isEqual(g[REGCA_BALANCE_ROWS[0]], 0.5, kTol);
        success *= isEqual(g[REGCA_BALANCE_ROWS[1]], 0.7, kTol);
        success *= isEqual(system.f(), 0.5, kTol);

        return success.report(__func__);
      }

      /// The voltage range and the current ceiling follow the LVPL switch and the service status
      TestOutcome regcaLimits()
      {
        using Parameter = OPF::Converter::RegcaParameters;

        TestStatus success = true;

        auto system  = machineSystem<RealT, OPF::Converter::Regca<RealT, IdxT>>(regcaData());
        success     *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        success *= isEqual(system.xLower().getData()[REGCA_VT], VL1) && isEqual(system.xUpper().getData()[REGCA_VT], VHVMAX);
        success *= isEqual(system.xUpper().getData()[REGCA_IPCMD], (MVA * MEGA<RealT> / VA_BASE) * IL1);
        success *= isEqual(system.gUpper().getData()[REGCA_LIMIT_ROW], ONE<RealT>);

        auto unlimited_data                      = regcaData();
        unlimited_data.parameters[Parameter::sL] = false;

        auto unlimited  = machineSystem<RealT, OPF::Converter::Regca<RealT, IdxT>>(unlimited_data);
        success        *= unlimited.allocate() == 0 && unlimited.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        success *= isEqual(unlimited.xLower().getData()[REGCA_VT], VA1) && isEqual(unlimited.xUpper().getData()[REGCA_VT], VHVMAX);
        success *= unlimited.xUpper().getData()[REGCA_IPCMD] == OPF::UNBOUNDED<RealT>;

        auto out_data                              = regcaData();
        out_data.parameters[Parameter::in_service] = false;

        auto out  = machineSystem<RealT, OPF::Converter::Regca<RealT, IdxT>>(out_data);
        success  *= out.allocate() == 0 && out.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        success *= isEqual(out.xLower().getData()[REGCA_VT], ZERO<RealT>) && out.xUpper().getData()[REGCA_VT] == OPF::UNBOUNDED<RealT>;
        success *= out.xUpper().getData()[REGCA_IPCMD] == OPF::UNBOUNDED<RealT>;

        return success.report(__func__);
      }

      /// Enzyme Jacobian entries equal the dependency-tracking derivatives
      TestOutcome regcaJacobian()
      {
        TestStatus success = true;

        auto system   = machineSystem<RealT, OPF::Converter::Regca<RealT, IdxT>>(regcaData());
        auto tracked  = machineSystem<VariableT, OPF::Converter::Regca<VariableT, IdxT>>(regcaData());
        success      *= jacobiansMatch(system, tracked, REGCA_X);

        return success.report(__func__);
      }

      /// Enzyme Hessian entries equal the closed-form second derivatives
      TestOutcome regcaHessian()
      {
        TestStatus success = true;

        auto  bus_owner   = std::make_unique<OPF::Bus<RealT, IdxT>>(busData(1));
        auto  regca_owner = std::make_unique<OPF::Converter::Regca<RealT, IdxT>>(regcaData());
        auto& converter   = *regca_owner;
        converter.setSystemBase(VA_BASE);
        success *= converter.connect(0, *bus_owner) == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        auto system  = makeSystem<RealT>(std::move(regca_owner), std::move(bus_owner));
        success     *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        setVariables(system, REGCA_X);
        setMultipliers(system, REGCA_LAMBDA);
        success *= converter.evaluateHessian(SIGMA) == 0;
        if (!success)
        {
          return success.report(__func__);
        }

        const RealT base     = MVA * MEGA<RealT> / VA_BASE;
        const RealT voltage  = REGCA_LAMBDA[REGCA_EQUATION_ROWS[0]];
        const RealT active   = REGCA_LAMBDA[REGCA_EQUATION_ROWS[1]];
        const RealT reactive = REGCA_LAMBDA[REGCA_EQUATION_ROWS[2]];
        const RealT square   = TWO<RealT> * (base * SIGMA + REGCA_LAMBDA[REGCA_LIMIT_ROW]);

        const EntryMap expected{{{REGCA_IR, REGCA_IR}, square},
                                {{REGCA_II, REGCA_II}, square},
                                {{REGCA_VT, REGCA_VT}, -TWO<RealT> * voltage},
                                {{REGCA_IPCMD, REGCA_VT}, -REGCA_LAMBDA[REGCA_EQUATION_ROWS[3]]},
                                {{REGCA_IQCMD, REGCA_VT}, -REGCA_LAMBDA[REGCA_EQUATION_ROWS[4]]},
                                {{REGCA_VR, REGCA_IR}, base * active},
                                {{REGCA_VR, REGCA_II}, -base * reactive},
                                {{REGCA_VR, REGCA_VR}, TWO<RealT> * voltage},
                                {{REGCA_VI, REGCA_IR}, base * reactive},
                                {{REGCA_VI, REGCA_II}, base * active},
                                {{REGCA_VI, REGCA_VI}, TWO<RealT> * voltage}};

        success *= matches(sum(converter.hessianEntries()), expected, kTol);

        return success.report(__func__);
      }

      /// An out-of-service converter has zero current and loading and the same entries
      TestOutcome outOfServiceRegca()
      {
        TestStatus success = true;

        auto data                                                    = regcaData();
        data.parameters[OPF::Converter::RegcaParameters::in_service] = false;

        success *= outOfService<OPF::Converter::Regca<RealT, IdxT>>(data, regcaData(), REGCA_X);

        return success.report(__func__);
      }

      /// The component base is positive, the ceiling is nonnegative, and the voltage range is ordered
      TestOutcome regcaConfiguration()
      {
        using Parameter = OPF::Converter::RegcaParameters;

        TestStatus success  = true;
        success            *= OPF::Converter::Regca<RealT, IdxT>(regcaData()).verify().passed();

        auto data                        = regcaData();
        data.parameters[Parameter::mva]  = ZERO<RealT>;
        success                         *= configurationRejected([&]()
                                         { return OPF::Converter::Regca<RealT, IdxT>(data).verify(); });

        data                             = regcaData();
        data.parameters[Parameter::IL1]  = -ONE<RealT>;
        success                         *= configurationRejected([&]()
                                         { return OPF::Converter::Regca<RealT, IdxT>(data).verify(); });

        data                                = regcaData();
        data.parameters[Parameter::Vhvmax]  = VA1;
        success                            *= configurationRejected([&]()
                                         { return OPF::Converter::Regca<RealT, IdxT>(data).verify(); });

        return success.report(__func__);
      }

      /// Exciter equation and field voltage limits at round numbers: a bus voltage of magnitude one
      TestOutcome sexsPti()
      {
        TestStatus success = true;

        auto system  = sexsPtiSystem<RealT>();
        success     *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        success *= isEqual(system.x().getData()[SEXSPTI_VREF], ONE<RealT>);
        success *= isEqual(system.gLower().getData()[SEXSPTI_ROWS[1]], EFDMIN);
        success *= isEqual(system.gUpper().getData()[SEXSPTI_ROWS[1]], EFDMAX);

        setVariables(system, SEXSPTI_X);
        success *= system.evaluateConstraints() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        const RealT* g = system.g().getData();

        // -1.5 + 100 (1.02 - 1), and the field voltage
        success *= isEqual(g[SEXSPTI_ROWS[0]], 0.5, kTol);
        success *= isEqual(g[SEXSPTI_ROWS[1]], 1.5, kTol);

        return success.report(__func__);
      }

      /// Enzyme Jacobian entries equal the dependency-tracking derivatives
      TestOutcome sexsPtiJacobian()
      {
        TestStatus success = true;

        auto system   = sexsPtiSystem<RealT>();
        auto tracked  = sexsPtiSystem<VariableT>();
        success      *= jacobiansMatch(system, tracked, SEXSPTI_X);

        return success.report(__func__);
      }

      /// Enzyme Hessian entries equal the closed-form second derivatives
      TestOutcome sexsPtiHessian()
      {
        TestStatus success = true;

        auto  bus      = std::make_unique<OPF::Bus<RealT, IdxT>>(busData(1));
        auto  genrou   = std::make_unique<OPF::Genrou<RealT, IdxT>>(genrouData());
        auto  owner    = std::make_unique<OPF::Exciter::SexsPti<RealT, IdxT>>(sexsPtiData());
        auto& exciter  = *owner;
        success       *= genrou->connect(0, *bus) == 0;
        success       *= exciter.connect(0, *bus) == 0;
        success       *= exciter.connect(1, *genrou, {GENROU_EFD, 0}) == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        auto system  = makeSystem<RealT>(std::move(owner), std::move(genrou), std::move(bus));
        success     *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        setVariables(system, SEXSPTI_X);
        setMultipliers(system, SEXSPTI_LAMBDA);
        success *= exciter.evaluateHessian(ONE<RealT>) == 0;
        if (!success)
        {
          return success.report(__func__);
        }

        // The voltage 0.6 + j 0.8 has magnitude one
        const RealT    regulator = SEXSPTI_LAMBDA[SEXSPTI_ROWS[0]];
        const RealT    vr        = SEXSPTI_X[SEXSPTI_BUS_VR];
        const RealT    vi        = SEXSPTI_X[SEXSPTI_BUS_VI];
        const EntryMap expected{{{SEXSPTI_BUS_VR, SEXSPTI_BUS_VR}, -regulator * GAIN * vi * vi},
                                {{SEXSPTI_BUS_VI, SEXSPTI_BUS_VR}, regulator * GAIN * vr * vi},
                                {{SEXSPTI_BUS_VI, SEXSPTI_BUS_VI}, -regulator * GAIN * vr * vr}};

        success *= matches(sum(exciter.hessianEntries()), expected, kTol);

        return success.report(__func__);
      }

      /// The gain is positive and the field voltage limits are ordered
      TestOutcome sexsPtiConfiguration()
      {
        using Parameter = OPF::Exciter::SexsPtiParameters;

        TestStatus success  = true;
        success            *= OPF::Exciter::SexsPti<RealT, IdxT>(sexsPtiData()).verify().passed();

        auto data                      = sexsPtiData();
        data.parameters[Parameter::K]  = ZERO<RealT>;
        success                       *= configurationRejected([&]()
                                         { return OPF::Exciter::SexsPti<RealT, IdxT>(data).verify(); });

        data                                = sexsPtiData();
        data.parameters[Parameter::Efdmin]  = EFDMAX;
        success                            *= configurationRejected([&]()
                                         { return OPF::Exciter::SexsPti<RealT, IdxT>(data).verify(); });

        return success.report(__func__);
      }

      /// The bus shunt adds its power to the balance, with derivatives in closed form
      TestOutcome busShunt()
      {
        TestStatus success = true;

        auto data                              = busData(1);
        data.parameters[OPF::BusParameters::G] = SHUNT_G;
        data.parameters[OPF::BusParameters::B] = SHUNT_B;

        auto  bus_owner  = std::make_unique<OPF::Bus<RealT, IdxT>>(data);
        auto& bus        = *bus_owner;
        auto  system     = makeSystem<RealT>(std::move(bus_owner));
        success         *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        const RealT* g = system.g().getData();

        setVariables(system, SHUNT_X);
        const RealT vr = SHUNT_X[0];
        const RealT vi = SHUNT_X[1];

        success *= system.evaluateConstraints() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        success *= isEqual(g[0], -SHUNT_G * (vr * vr + vi * vi));
        success *= isEqual(g[1], SHUNT_B * (vr * vr + vi * vi));

        success *= bus.evaluateJacobian() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        success *= matches(sum(bus.jacobianEntries()),
                           EntryMap{{{0, 0}, -TWO<RealT> * SHUNT_G * vr},
                                    {{0, 1}, -TWO<RealT> * SHUNT_G * vi},
                                    {{1, 0}, TWO<RealT> * SHUNT_B * vr},
                                    {{1, 1}, TWO<RealT> * SHUNT_B * vi},
                                    {{2, 0}, TWO<RealT> * vr},
                                    {{2, 1}, TWO<RealT> * vi}},
                           kTol);

        setMultipliers(system, SHUNT_LAMBDA);
        success *= bus.evaluateHessian(ONE<RealT>) == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        const RealT hessian = TWO<RealT> * (-SHUNT_G * SHUNT_LAMBDA[0] + SHUNT_B * SHUNT_LAMBDA[1]);

        success *= matches(sum(bus.hessianEntries()), EntryMap{{{0, 0}, hessian}, {{1, 1}, hessian}}, kTol);

        return success.report(__func__);
      }

      /// Devices supply the bus balance, the squared magnitude has the limits,
      /// and a reference bus fixes its imaginary voltage at zero
      TestOutcome bus()
      {
        TestStatus success = true;

        auto data                                 = busData(3);
        data.parameters[OPF::BusParameters::Vmin] = VMIN;
        data.parameters[OPF::BusParameters::Vmax] = VMAX;

        auto  bus_owner  = std::make_unique<OPF::Bus<RealT, IdxT>>(data);
        auto& bus        = *bus_owner;
        auto  system     = makeSystem<RealT>(std::move(bus_owner));
        success         *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        const RealT* x = system.x().getData();

        success *= system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        success *= isEqual(x[0], ONE<RealT>) && isEqual(x[1], ZERO<RealT>);
        for (IdxT j = 0; j < system.size(); ++j)
        {
          success *= std::isinf(system.xLower().getData()[j]) && std::isinf(system.xUpper().getData()[j]);
        }

        // The balance is an equality at zero, and the squared magnitude an inequality within the limits
        const RealT* g_lower  = system.gLower().getData();
        const RealT* g_upper  = system.gUpper().getData();
        success              *= system.sizeConstraints() == 3;
        success              *= system.tag() == std::vector<bool>{false, false, true};
        success              *= isEqual(g_lower[0], ZERO<RealT>) && isEqual(g_upper[0], ZERO<RealT>);
        success              *= isEqual(g_lower[1], ZERO<RealT>) && isEqual(g_upper[1], ZERO<RealT>);
        success              *= isEqual(g_lower[2], VMIN * VMIN) && isEqual(g_upper[2], VMAX * VMAX);

        setVariables(system, BUS_X);
        const RealT vr = BUS_X[0];
        const RealT vi = BUS_X[1];

        success *= system.evaluateConstraints() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        const RealT* g  = system.g().getData();
        success        *= isEqual(g[0], ZERO<RealT>) && isEqual(g[1], ZERO<RealT>);
        success        *= isEqual(g[2], vr * vr + vi * vi);

        success *= bus.evaluateJacobian() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        // A bus without a shunt contributes nothing to its balance
        success *= matches(sum(bus.jacobianEntries()),
                           EntryMap{{{0, 0}, ZERO<RealT>},
                                    {{0, 1}, ZERO<RealT>},
                                    {{1, 0}, ZERO<RealT>},
                                    {{1, 1}, ZERO<RealT>},
                                    {{2, 0}, TWO<RealT> * vr},
                                    {{2, 1}, TWO<RealT> * vi}},
                           kTol);

        setMultipliers(system, BUS_LAMBDA);
        success *= bus.evaluateHessian(ONE<RealT>) == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        const RealT hessian = TWO<RealT> * BUS_LAMBDA[2];

        success *= matches(sum(bus.hessianEntries()), EntryMap{{{0, 0}, hessian}, {{1, 1}, hessian}}, kTol);

        data.parameters[OPF::BusParameters::reference]  = true;
        auto reference_owner                            = std::make_unique<OPF::Bus<RealT, IdxT>>(data);
        auto reference_system                           = makeSystem<RealT>(std::move(reference_owner));
        success                                        *= reference_system.allocate() == 0 && reference_system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        success *= std::isinf(reference_system.xLower().getData()[0]) && std::isinf(reference_system.xUpper().getData()[0]);
        success *= isEqual(reference_system.xLower().getData()[1], ZERO<RealT>) && isEqual(reference_system.xUpper().getData()[1], ZERO<RealT>);

        return success.report(__func__);
      }

      /// Constant-power demand has zero derivatives and is zero out of service
      TestOutcome loadConstantPower()
      {
        TestStatus success = true;

        OPF::LoadData<RealT, IdxT> data;
        data.id                                 = "load_2";
        data.ports[OPF::LoadPorts::bus]         = 2;
        data.parameters[OPF::LoadParameters::P] = LOAD_P;
        data.parameters[OPF::LoadParameters::Q] = LOAD_Q;

        auto  bus_owner                                   = std::make_unique<OPF::Bus<RealT, IdxT>>(busData(2));
        auto& bus                                         = *bus_owner;
        auto  load_owner                                  = std::make_unique<OPF::Load<RealT, IdxT>>(data);
        auto& load                                        = *load_owner;
        data.id                                           = "load_2_out_of_service";
        data.parameters[OPF::LoadParameters::in_service]  = false;
        auto  out_of_service_owner                        = std::make_unique<OPF::Load<RealT, IdxT>>(data);
        auto& out_of_service                              = *out_of_service_owner;
        success                                          *= load.connect(0, bus) == 0;
        success                                          *= out_of_service.connect(0, bus) == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        auto system  = makeSystem<RealT>(std::move(load_owner), std::move(out_of_service_owner), std::move(bus_owner));
        success     *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        const RealT* g = system.g().getData();

        setVariables(system, LOAD_X);

        // The out-of-service load adds no demand
        success *= system.evaluateConstraints() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        success *= isEqual(g[0], -LOAD_P) && isEqual(g[1], -LOAD_Q);

        const std::vector<RealT> lambda(system.sizeConstraints(), ONE<RealT>);
        setMultipliers(system, lambda);
        success *= load.evaluateJacobian() == 0;
        success *= load.evaluateHessian(ONE<RealT>) == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        for (const RealT value : values(load.jacobianEntries()))
        {
          success *= isEqual(value, ZERO<RealT>);
        }
        for (const RealT value : values(load.hessianEntries()))
        {
          success *= isEqual(value, ZERO<RealT>);
        }

        return success.report(__func__);
      }

      /// ZIP demand at each voltage, in closed form, and none out of service
      TestOutcome loadEqualities()
      {
        TestStatus success = true;
        for (const bool in_service : {true, false})
        {
          for (const ZipParts& zip : ZIP_PARTS)
          {
            auto system  = loadSystem<RealT>(loadData(in_service, zip));
            success     *= system.allocate() == 0 && system.initialize() == 0;
            if (!success)
            {
              return success.report(__func__);
            }
            for (const auto& voltage : ZIP_VOLTAGES)
            {
              setVariables(system, voltage);
              success *= system.evaluateConstraints() == 0;
              if (!success)
              {
                return success.report(__func__);
              }
              const RealT v2 = voltage[0] * voltage[0] + voltage[1] * voltage[1];
              const RealT v  = std::sqrt(v2);
              const RealT u  = status(in_service);

              success *= isEqual(system.g().getData()[0], -u * (LOAD_P + zip.Pi * v + zip.Pz * v2), kTol);
              success *= isEqual(system.g().getData()[1], -u * (LOAD_Q + zip.Qi * v + zip.Qz * v2), kTol);
            }
          }
        }
        return success.report(__func__);
      }

      /// Enzyme Jacobian entries equal the dependency-tracking and closed-form derivatives
      TestOutcome loadJacobian()
      {
        TestStatus success = true;
        for (const bool in_service : {true, false})
        {
          for (const ZipParts& zip : ZIP_PARTS)
          {
            const auto data     = loadData(in_service, zip);
            auto       system   = loadSystem<RealT>(data);
            auto       tracked  = loadSystem<VariableT>(data);
            success            *= system.allocate() == 0 && system.initialize() == 0;
            success            *= tracked.allocate() == 0 && tracked.initialize() == 0;
            if (!success)
            {
              return success.report(__func__);
            }
            for (const auto& voltage : ZIP_VOLTAGES)
            {
              setVariables(system, voltage);
              setVariables(tracked, voltage);
              success *= system.evaluateJacobian() == 0;
              success *= tracked.evaluateJacobian() == 0;
              if (!success)
              {
                return success.report(__func__);
              }
              const auto  actual   = MapFromCsr(system.getCsrJacobian());
              const auto  expected = MapFromCsr(tracked.getCsrJacobian());
              const RealT v        = std::hypot(voltage[0], voltage[1]);
              const RealT u        = status(in_service);

              // Derivative of the demand over each voltage component, divided by that component
              const std::array<RealT, 2> slope{u * (zip.Pi / v + TWO<RealT> * zip.Pz),
                                               u * (zip.Qi / v + TWO<RealT> * zip.Qz)};
              for (IdxT row = 0; row < slope.size(); ++row)
              {
                success *= isEqual(actual.at(row), expected.at(row), kTol);
                success *= isEqual(actual.at(row), DependencyMap{{0, -slope[row] * voltage[0]}, {1, -slope[row] * voltage[1]}}, kTol);
              }
            }
          }
        }
        return success.report(__func__);
      }

      /// Enzyme Hessian entries equal the closed-form second derivatives
      TestOutcome loadHessian()
      {
        TestStatus success = true;
        for (const bool in_service : {true, false})
        {
          for (const ZipParts& zip : ZIP_PARTS)
          {
            auto system  = loadSystem<RealT>(loadData(in_service, zip));
            success     *= system.allocate() == 0 && system.initialize() == 0;
            if (!success)
            {
              return success.report(__func__);
            }
            const auto [current, impedance] = loadWeights(in_service, zip);
            for (const auto& voltage : ZIP_VOLTAGES)
            {
              setVariables(system, voltage);
              setMultipliers(system, LOAD_LAMBDA);
              success *= system.evaluateHessian(ONE<RealT>) == 0;
              if (!success)
              {
                return success.report(__func__);
              }
              const RealT vr = voltage[0];
              const RealT vi = voltage[1];
              const RealT v2 = vr * vr + vi * vi;
              const RealT v3 = v2 * std::sqrt(v2);

              const DependencyMap row0{{0, current * vi * vi / v3 + TWO<RealT> * impedance}};
              const DependencyMap row1{{0, -current * vr * vi / v3}, {1, current * vr * vr / v3 + TWO<RealT> * impedance}};

              const auto actual  = MapFromCsr(system.getCsrHessian());
              success           *= isEqual(actual.at(0), row0, kTol);
              success           *= isEqual(actual.at(1), row1, kTol);
            }
          }
        }
        return success.report(__func__);
      }

      /// Demands are finite reals, integers count as reals, and the service status is a boolean
      TestOutcome loadConfiguration()
      {
        TestStatus                 success = true;
        OPF::LoadData<RealT, IdxT> data;
        success *= OPF::Load<RealT, IdxT>(data).verify().passed();

        data.parameters  = {{OPF::LoadParameters::P, IdxT{1}}};
        success         *= OPF::Load<RealT, IdxT>(data).verify().passed();

        for (const auto parameter : {OPF::LoadParameters::P,
                                     OPF::LoadParameters::Q,
                                     OPF::LoadParameters::Pi,
                                     OPF::LoadParameters::Qi,
                                     OPF::LoadParameters::Pz,
                                     OPF::LoadParameters::Qz})
        {
          data.parameters  = {{parameter, std::numeric_limits<RealT>::infinity()}};
          success         *= configurationRejected([&]()
                                           { return OPF::Load<RealT, IdxT>(data).verify(); });
          data.parameters  = {{parameter, true}};
          success         *= configurationRejected([&]()
                                           { return OPF::Load<RealT, IdxT>(data).verify(); });
        }

        data.parameters  = {{OPF::LoadParameters::in_service, IdxT{1}}};
        success         *= configurationRejected([&]()
                                         { return OPF::Load<RealT, IdxT>(data).verify(); });

        return success.report(__func__);
      }

    private:
      /// Constant-current and constant-impedance demands of a ZIP load
      struct ZipParts
      {
        RealT Pi;
        RealT Qi;
        RealT Pz;
        RealT Qz;
      };

      /// Constant power only, constant current, constant impedance, and all three parts
      static constexpr std::array<ZipParts, 4> ZIP_PARTS{{{0.0, 0.0, 0.0, 0.0},
                                                          {0.5, -0.2, 0.0, 0.0},
                                                          {0.0, 0.0, 0.3, 0.1},
                                                          {0.4, 0.15, 0.25, -0.05}}};

      static constexpr std::array<std::array<RealT, 2>, 3> ZIP_VOLTAGES{{{1.1, 0.0}, {0.8, -0.6}, {1.15, 0.2}}};
      static constexpr std::array<RealT, 3>                LOAD_LAMBDA{0.7, -0.4, 0.0};

      static OPF::LoadData<RealT, IdxT> loadData(bool in_service, const ZipParts& zip)
      {
        OPF::LoadData<RealT, IdxT> data;
        data.id         = "zip";
        data.parameters = {{OPF::LoadParameters::P, LOAD_P},
                           {OPF::LoadParameters::Q, LOAD_Q},
                           {OPF::LoadParameters::Pi, zip.Pi},
                           {OPF::LoadParameters::Qi, zip.Qi},
                           {OPF::LoadParameters::Pz, zip.Pz},
                           {OPF::LoadParameters::Qz, zip.Qz},
                           {OPF::LoadParameters::in_service, in_service}};
        return data;
      }

      /// Service status as the factor the models apply
      static RealT status(bool in_service)
      {
        if (in_service)
        {
          return ONE<RealT>;
        }
        return ZERO<RealT>;
      }

      /// Multiplier-weighted constant-current and constant-impedance demands, signed as power into the bus
      static std::pair<RealT, RealT> loadWeights(bool in_service, const ZipParts& zip)
      {
        const RealT u = status(in_service);
        return {-u * (LOAD_LAMBDA[0] * zip.Pi + LOAD_LAMBDA[1] * zip.Qi),
                -u * (LOAD_LAMBDA[0] * zip.Pz + LOAD_LAMBDA[1] * zip.Qz)};
      }

      template <typename ScalarT>
      static OPF::SystemModel<ScalarT, IdxT> loadSystem(const OPF::LoadData<RealT, IdxT>& data)
      {
        auto bus  = std::make_unique<OPF::Bus<ScalarT, IdxT>>(busData(1));
        auto load = std::make_unique<OPF::Load<ScalarT, IdxT>>(data);
        if (load->connect(0, *bus) != 0)
        {
          throw std::invalid_argument("Invalid load test connection");
        }
        return makeSystem<ScalarT>(std::move(load), std::move(bus));
      }

      template <typename ScalarT>
      static OPF::SystemModel<ScalarT, IdxT> genrouSystem(const OPF::GenrouData<RealT, IdxT>& data)
      {
        auto bus    = std::make_unique<OPF::Bus<ScalarT, IdxT>>(busData(1));
        auto genrou = std::make_unique<OPF::Genrou<ScalarT, IdxT>>(data);
        genrou->setSystemBase(VA_BASE);
        if (genrou->connect(0, *bus) != 0)
        {
          throw std::invalid_argument("Invalid genrou test connection");
        }
        return makeSystem<ScalarT>(std::move(genrou), std::move(bus));
      }

      /// Injection device ahead of its bus
      template <typename ScalarT, typename ModelT, typename DataT>
      static OPF::SystemModel<ScalarT, IdxT> machineSystem(const DataT& data)
      {
        auto bus    = std::make_unique<OPF::Bus<ScalarT, IdxT>>(busData(1));
        auto device = std::make_unique<ModelT>(data);
        device->setSystemBase(VA_BASE);
        if (device->connect(0, *bus) != 0)
        {
          throw std::invalid_argument("Invalid machine test connection");
        }
        return makeSystem<ScalarT>(std::move(device), std::move(bus));
      }

      /// SEXS-PTI exciter ahead of the machine and bus it reads
      template <typename ScalarT>
      static OPF::SystemModel<ScalarT, IdxT> sexsPtiSystem()
      {
        auto bus     = std::make_unique<OPF::Bus<ScalarT, IdxT>>(busData(1));
        auto genrou  = std::make_unique<OPF::Genrou<ScalarT, IdxT>>(genrouData());
        auto exciter = std::make_unique<OPF::Exciter::SexsPti<ScalarT, IdxT>>(sexsPtiData());
        genrou->setSystemBase(VA_BASE);
        if (genrou->connect(0, *bus) != 0
            || exciter->connect(0, *bus) != 0
            || exciter->connect(1, *genrou, {GENROU_EFD, 0}) != 0)
        {
          throw std::invalid_argument("Invalid sexspti test connections");
        }
        return makeSystem<ScalarT>(std::move(exciter), std::move(genrou), std::move(bus));
      }

      /// True if the Enzyme Jacobian of `system` equals the dependency-tracking Jacobian of `tracked` at `point`
      static bool jacobiansMatch(OPF::SystemModel<RealT, IdxT>&     system,
                                 OPF::SystemModel<VariableT, IdxT>& tracked,
                                 std::span<const RealT>             point)
      {
        if (system.allocate() != 0 || system.initialize() != 0 || tracked.allocate() != 0 || tracked.initialize() != 0)
        {
          return false;
        }
        setVariables(system, point);
        setVariables(tracked, point);
        if (system.evaluateJacobian() != 0 || tracked.evaluateJacobian() != 0)
        {
          return false;
        }

        const auto actual   = MapFromCsr(system.getCsrJacobian());
        const auto expected = MapFromCsr(tracked.getCsrJacobian());
        bool       match    = true;
        for (IdxT row = 0; row < system.sizeConstraints(); ++row)
        {
          if (!isEqual(actual.at(row), expected.at(row), kTol))
          {
            match = false;
          }
        }
        return match;
      }

      /// True if the out-of-service device of `data` has zero current and loading and the entry counts of the in-service one
      template <typename ModelT, typename DataT>
      static bool outOfService(const DataT& data, const DataT& in_service_data, std::span<const RealT> point)
      {
        auto  active_bus    = std::make_unique<OPF::Bus<RealT, IdxT>>(busData(1));
        auto  active_owner  = std::make_unique<ModelT>(in_service_data);
        auto& active_device = *active_owner;
        auto  bus           = std::make_unique<OPF::Bus<RealT, IdxT>>(busData(1));
        auto  owner         = std::make_unique<ModelT>(data);
        auto& device        = *owner;
        active_device.setSystemBase(VA_BASE);
        device.setSystemBase(VA_BASE);
        if (active_device.connect(0, *active_bus) != 0 || device.connect(0, *bus) != 0)
        {
          return false;
        }
        auto active = makeSystem<RealT>(std::move(active_owner), std::move(active_bus));
        auto system = makeSystem<RealT>(std::move(owner), std::move(bus));
        if (active.allocate() != 0 || active.initialize() != 0 || system.allocate() != 0 || system.initialize() != 0)
        {
          return false;
        }

        const RealT* lower = system.xLower().getData();
        const RealT* upper = system.xUpper().getData();

        bool check = isEqual(lower[GENROU_IR], ZERO<RealT>) && isEqual(upper[GENROU_IR], ZERO<RealT>)
                     && isEqual(lower[GENROU_II], ZERO<RealT>) && isEqual(upper[GENROU_II], ZERO<RealT>);

        setVariables(active, point);
        setVariables(system, point);
        if (device.evaluateObjective() != 0
            || active_device.evaluateJacobian() != 0
            || active_device.evaluateHessian(ONE<RealT>) != 0
            || device.evaluateJacobian() != 0
            || device.evaluateHessian(ONE<RealT>) != 0)
        {
          return false;
        }
        if (!isEqual(device.f(), ZERO<RealT>)
            || device.jacobianEntries().nnz != active_device.jacobianEntries().nnz
            || device.hessianEntries().nnz != active_device.hessianEntries().nnz)
        {
          check = false;
        }
        return check;
      }

      /// Hessian of the loading, the limit, and the powers of a machine with resistance `RA` at `SIGMA` and
      /// `GENROU_LAMBDA`, with zeros for the entries of its other equations among the current and the voltage
      static EntryMap machineHessian(IdxT VR, IdxT VI)
      {
        const RealT base       = MVA * MEGA<RealT> / VA_BASE;
        const RealT mechanical = GENROU_LAMBDA[GENROU_EQUATION_ROWS[0]];
        const RealT limit      = GENROU_LAMBDA[GENROU_LIMIT_ROW];
        const RealT active     = GENROU_LAMBDA[GENROU_BALANCE_ROWS[0]];
        const RealT reactive   = GENROU_LAMBDA[GENROU_BALANCE_ROWS[1]];
        const RealT square     = TWO<RealT> * (base * (SIGMA + mechanical * RA) + limit);

        return {{{GENROU_IR, GENROU_IR}, square},
                {{GENROU_II, GENROU_IR}, ZERO<RealT>},
                {{GENROU_II, GENROU_II}, square},
                {{VR, GENROU_IR}, base * (mechanical + active)},
                {{VR, GENROU_II}, -base * reactive},
                {{VR, VR}, ZERO<RealT>},
                {{VI, GENROU_IR}, base * reactive},
                {{VI, GENROU_II}, base * (mechanical + active)},
                {{VI, VR}, ZERO<RealT>},
                {{VI, VI}, ZERO<RealT>}};
      }

      /// Governor ahead of the machine and bus it reads
      template <typename ScalarT>
      static OPF::SystemModel<ScalarT, IdxT> tgov1System()
      {
        auto bus      = std::make_unique<OPF::Bus<ScalarT, IdxT>>(busData(1));
        auto genrou   = std::make_unique<OPF::Genrou<ScalarT, IdxT>>(genrouData());
        auto governor = std::make_unique<OPF::Governor::Tgov1<ScalarT, IdxT>>(tgov1Data());
        genrou->setSystemBase(VA_BASE);
        governor->setSystemBase(VA_BASE);
        if (genrou->connect(0, *bus) != 0 || governor->connect(0, *genrou, {GENROU_PM, 0}) != 0)
        {
          throw std::invalid_argument("Invalid tgov1 test connections");
        }
        return makeSystem<ScalarT>(std::move(governor), std::move(genrou), std::move(bus));
      }

      /// Exciter ahead of the machine and bus it reads
      template <typename ScalarT>
      static OPF::SystemModel<ScalarT, IdxT> ieeet1System(const OPF::Exciter::Ieeet1Data<RealT, IdxT>& data)
      {
        auto bus     = std::make_unique<OPF::Bus<ScalarT, IdxT>>(busData(1));
        auto genrou  = std::make_unique<OPF::Genrou<ScalarT, IdxT>>(genrouData());
        auto exciter = std::make_unique<OPF::Exciter::Ieeet1<ScalarT, IdxT>>(data);
        genrou->setSystemBase(VA_BASE);
        if (genrou->connect(0, *bus) != 0
            || exciter->connect(0, *bus) != 0
            || exciter->connect(1, *genrou, {GENROU_EFD, 0}) != 0)
        {
          throw std::invalid_argument("Invalid ieeet1 test connections");
        }
        return makeSystem<ScalarT>(std::move(exciter), std::move(genrou), std::move(bus));
      }

      template <typename ScalarT>
      static OPF::SystemModel<ScalarT, IdxT>
      branchSystem(std::unique_ptr<OPF::Branch<ScalarT, IdxT>> branch)
      {
        auto bus1 = std::make_unique<OPF::Bus<ScalarT, IdxT>>(busData(1));
        auto bus2 = std::make_unique<OPF::Bus<ScalarT, IdxT>>(busData(2));
        if (branch->connect(0, *bus1) != 0 || branch->connect(1, *bus2) != 0)
        {
          throw std::invalid_argument("Invalid branch test connections");
        }
        return makeSystem<ScalarT>(std::move(branch), std::move(bus1), std::move(bus2));
      }

      static constexpr const char* BRANCH_ID = "branch_1_2";

      static constexpr RealT R     = 0.1;
      static constexpr RealT X     = 0.1;
      static constexpr RealT G     = 0.2;
      static constexpr RealT B     = 0.4;
      static constexpr RealT GMAG  = 0.05;
      static constexpr RealT BMAG  = 0.1;
      static constexpr RealT TAP   = 2.0;
      static constexpr RealT PHASE = std::numbers::pi / 2.0;
      static constexpr RealT SMAX  = 1.2;

      /// Admittances g_k1, b_k1, g_k2, b_k2 of the current into bus k: series
      /// admittance 5 - j5, tap 2 at 90 degrees, and the shunts
      static constexpr std::array<RealT, 4> BUS1_ADMITTANCE = {-1.4, 0.95, 2.5, 2.5};
      static constexpr std::array<RealT, 4> BUS2_ADMITTANCE = {-2.5, -2.5, -5.1, 4.8};

      /// Constraints of a branch system: S1 and S2, then P, Q, and VM2 of each bus
      static constexpr std::array<IdxT, 2> BRANCH_FLOW_ROWS{0, 1};
      static constexpr std::array<IdxT, 4> BRANCH_BALANCE_ROWS{2, 3, 5, 6};

      static constexpr IdxT BRANCH_JACOBIAN_NNZ = 24;
      static constexpr IdxT BRANCH_HESSIAN_NNZ  = 10;

      static constexpr RealT PMIN  = 0.1;
      static constexpr RealT PMAX  = 0.9;
      static constexpr RealT QMIN  = -0.4;
      static constexpr RealT QMAX  = 0.4;
      static constexpr RealT C0    = 3.0;
      static constexpr RealT C1    = 11.0;
      static constexpr RealT C2    = 0.7;
      static constexpr RealT SIGMA = 1.7;

      static constexpr RealT VA_BASE = 100.0e6;
      static constexpr RealT MVA     = 200.0;
      static constexpr RealT RA      = 0.05;

      /// Variables of a machine system: the current, mechanical power, field voltage, and saturation, then the bus voltage
      static constexpr IdxT GENROU_IR   = 0;
      static constexpr IdxT GENROU_II   = 1;
      static constexpr IdxT GENROU_EFD  = 3;
      static constexpr IdxT GENROU_KSAT = 4;
      static constexpr IdxT GENROU_VR   = 5;
      static constexpr IdxT GENROU_VI   = 6;

      /// Constraints of a machine system: its three equations and its limit, then P, Q, and VM2 of the bus
      static constexpr std::array<IdxT, 3> GENROU_EQUATION_ROWS{0, 1, 2};
      static constexpr IdxT                GENROU_LIMIT_ROW = 3;
      static constexpr std::array<IdxT, 2> GENROU_BALANCE_ROWS{4, 5};

      static constexpr IdxT GENROU_JACOBIAN_NNZ = 26;
      static constexpr IdxT GENROU_HESSIAN_NNZ  = 15;

      /// Current 0.5 in phase with a voltage of one, mechanical power 0.9, field voltage 1, and no saturation
      static constexpr std::array<RealT, 7> GENROU_X{0.5, 0.0, 0.9, 1.0, 0.0, 1.0, 0.0};
      static constexpr std::array<RealT, 7> GENROU_NO_LOAD{0.0, 0.0, 0.0, 1.1, 0.1, 1.0, 0.0};
      static constexpr std::array<RealT, 7> GENROU_POINT{0.4, -0.3, 0.7, 1.6, 0.08, 1.02, 0.05};
      static constexpr std::array<RealT, 7> GENROU_LAMBDA{0.3, 0.0, 0.0, -0.4, 1.5, -0.7, 0.0};

      /// Mechanical power of a machine among its own variables
      static constexpr IdxT GENROU_PM = 2;

      static constexpr RealT PVMIN = 0.1;
      static constexpr RealT PVMAX = 0.9;
      static constexpr RealT KA    = 50.0;
      static constexpr RealT KE    = 0.5;
      static constexpr RealT VRMIN = -2.0;
      static constexpr RealT VRMAX = 2.0;

      /// Saturation coefficient of the points 1 and 2 with factors 0 and 0.25
      static constexpr RealT SB = 0.5;

      /// Variables of a governor system: the valve and reference, then the machine, then the bus
      static constexpr IdxT                 TGOV1_PV = 0;
      static constexpr std::array<IdxT, 2>  TGOV1_ROWS{0, 1};
      static constexpr std::array<RealT, 9> TGOV1_X{0.4, 0.03, 0.5, 0.0, 1.0, 1.25, 0.0, 1.0, 0.0};

      /// Variables of an exciter system: the regulator, slope margin, saturation, and reference, then the machine, then the bus
      static constexpr IdxT IEEET1_VREG   = 0;
      static constexpr IdxT IEEET1_KE     = 1;
      static constexpr IdxT IEEET1_VREF   = 3;
      static constexpr IdxT IEEET1_EFD    = 7;
      static constexpr IdxT IEEET1_BUS_VR = 9;
      static constexpr IdxT IEEET1_BUS_VI = 10;

      static constexpr std::array<IdxT, 3>   IEEET1_ROWS{0, 1, 2};
      static constexpr std::array<RealT, 11> IEEET1_X{1.4, 0.5, 0.3, 1.05, 0.5, 0.0, 1.0, 2.0, 0.0, 0.6, 0.8};
      static constexpr std::array<RealT, 10> IEEET1_LAMBDA{0.3, -0.7, 0.4, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};

      /// Variables of a classical machine system: the current, mechanical power, and field voltage, then the bus voltage
      static constexpr IdxT GENCLASSICAL_VR = 4;
      static constexpr IdxT GENCLASSICAL_VI = 5;

      /// Constraints of a classical machine system: its two equations and its limit, then P, Q, and VM2 of the bus
      static constexpr std::array<IdxT, 2> GENCLASSICAL_EQUATION_ROWS{0, 1};
      static constexpr IdxT                GENCLASSICAL_LIMIT_ROW = 2;
      static constexpr std::array<IdxT, 2> GENCLASSICAL_BALANCE_ROWS{3, 4};

      /// Current 0.5 in phase with a voltage of one, mechanical power 0.9, and field voltage 1
      static constexpr std::array<RealT, 6> GENCLASSICAL_X{0.5, 0.0, 0.9, 1.0, 1.0, 0.0};
      static constexpr std::array<RealT, 6> GENCLASSICAL_POINT{0.4, -0.3, 0.7, 1.6, 1.02, 0.05};

      /// The multipliers of `GENROU_LAMBDA` without the saturation equation
      static constexpr std::array<RealT, 6> GENCLASSICAL_LAMBDA{0.3, 0.0, -0.4, 1.5, -0.7, 0.0};

      static constexpr RealT IL1    = 1.1;
      static constexpr RealT VL1    = 0.9;
      static constexpr RealT VA1    = 0.8;
      static constexpr RealT VHVMAX = 1.2;

      /// Variables of a converter system: the current, voltage magnitude, powers, and commands, then the bus voltage
      static constexpr IdxT REGCA_IR    = 0;
      static constexpr IdxT REGCA_II    = 1;
      static constexpr IdxT REGCA_VT    = 2;
      static constexpr IdxT REGCA_IPCMD = 5;
      static constexpr IdxT REGCA_IQCMD = 6;
      static constexpr IdxT REGCA_VR    = 7;
      static constexpr IdxT REGCA_VI    = 8;

      /// Constraints of a converter system: its five equations and its limit, then P, Q, and VM2 of the bus
      static constexpr std::array<IdxT, 5> REGCA_EQUATION_ROWS{0, 1, 2, 3, 4};
      static constexpr IdxT                REGCA_LIMIT_ROW = 5;
      static constexpr std::array<IdxT, 2> REGCA_BALANCE_ROWS{6, 7};

      /// Current 0.5, voltage magnitude 0.9, powers 0.5 and 0.7, and commands 0.4 and 0.6 at the voltage 0.6 + j 0.8
      static constexpr std::array<RealT, 9> REGCA_X{0.5, 0.0, 0.9, 0.5, 0.7, 0.4, 0.6, 0.6, 0.8};
      static constexpr std::array<RealT, 9> REGCA_LAMBDA{0.3, -0.2, 1.5, -0.7, 0.4, -0.4, 2.1, 0.6, 0.0};

      static constexpr RealT GAIN   = 100.0;
      static constexpr RealT EFDMIN = 0.0;
      static constexpr RealT EFDMAX = 4.0;

      /// Variables of a SEXS-PTI system: the reference, then the machine, then the bus
      static constexpr IdxT SEXSPTI_VREF   = 0;
      static constexpr IdxT SEXSPTI_BUS_VR = 6;
      static constexpr IdxT SEXSPTI_BUS_VI = 7;

      static constexpr std::array<IdxT, 2>  SEXSPTI_ROWS{0, 1};
      static constexpr std::array<RealT, 8> SEXSPTI_X{1.02, 0.5, 0.0, 1.0, 1.5, 0.0, 0.6, 0.8};
      static constexpr std::array<RealT, 9> SEXSPTI_LAMBDA{0.3, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};

      static constexpr RealT SHUNT_G = 0.05;
      static constexpr RealT SHUNT_B = 0.3;

      static constexpr RealT VMIN = 0.9;
      static constexpr RealT VMAX = 1.1;

      static constexpr RealT LOAD_P = 0.6;
      static constexpr RealT LOAD_Q = 0.2;

      static constexpr std::array<RealT, 4> POWER_X{1.0, 0.0, 0.0, 1.0};
      static constexpr std::array<RealT, 4> BRANCH_X{1.02, 0.12, 0.96, -0.08};
      static constexpr std::array<RealT, 8> BRANCH_LAMBDA{0.3, -0.2, 1.5, -0.7, 0.0, 2.1, 0.4, 0.0};
      static constexpr std::array<RealT, 4> FLAT_START{1.0, 0.0, 1.0, 0.0};
      static constexpr std::array<RealT, 4> GENERATOR_X{0.3, 0.1, 1.01, 0.05};
      static constexpr std::array<RealT, 2> SHUNT_X{0.98, 0.1};
      static constexpr std::array<RealT, 3> SHUNT_LAMBDA{1.3, -0.6, 0.0};
      static constexpr std::array<RealT, 2> BUS_X{1.02, -0.05};
      static constexpr std::array<RealT, 3> BUS_LAMBDA{0.0, 0.0, 1.3};
      static constexpr std::array<RealT, 2> LOAD_X{1.01, -0.05};

      static OPF::BusData<RealT, IdxT> busData(IdxT number)
      {
        OPF::BusData<RealT, IdxT> data;
        data.number = number;
        return data;
      }

      static OPF::BranchData<RealT, IdxT> branchData()
      {
        OPF::BranchData<RealT, IdxT> data;
        data.id                                       = BRANCH_ID;
        data.ports[OPF::BranchPorts::bus1]            = 1;
        data.ports[OPF::BranchPorts::bus2]            = 2;
        data.parameters[OPF::BranchParameters::R]     = R;
        data.parameters[OPF::BranchParameters::X]     = X;
        data.parameters[OPF::BranchParameters::G]     = G;
        data.parameters[OPF::BranchParameters::B]     = B;
        data.parameters[OPF::BranchParameters::Gmag]  = GMAG;
        data.parameters[OPF::BranchParameters::Bmag]  = BMAG;
        data.parameters[OPF::BranchParameters::tap]   = TAP;
        data.parameters[OPF::BranchParameters::phase] = PHASE;
        data.parameters[OPF::BranchParameters::Smax]  = SMAX;
        return data;
      }

      static OPF::GeneratorData<RealT, IdxT> generatorData()
      {
        OPF::GeneratorData<RealT, IdxT> data;
        data.id                                         = "gen_1";
        data.ports[OPF::GeneratorPorts::bus]            = 1;
        data.parameters[OPF::GeneratorParameters::Pmin] = PMIN;
        data.parameters[OPF::GeneratorParameters::Pmax] = PMAX;
        data.parameters[OPF::GeneratorParameters::Qmin] = QMIN;
        data.parameters[OPF::GeneratorParameters::Qmax] = QMAX;
        data.parameters[OPF::GeneratorParameters::c0]   = C0;
        data.parameters[OPF::GeneratorParameters::c1]   = C1;
        data.parameters[OPF::GeneratorParameters::c2]   = C2;
        return data;
      }

      /// No resistance, no saturation, and equal reactances on both axes, so the field voltage is |V + j Xd I|
      static OPF::GenrouData<RealT, IdxT> genrouData()
      {
        OPF::GenrouData<RealT, IdxT> data;
        data.id                                      = "1_1_genrou";
        data.ports[OPF::GenrouPorts::bus]            = 1;
        data.parameters[OPF::GenrouParameters::Ra]   = 0.0;
        data.parameters[OPF::GenrouParameters::Xd]   = 1.5;
        data.parameters[OPF::GenrouParameters::Xdpp] = 0.25;
        data.parameters[OPF::GenrouParameters::Xq]   = 1.5;
        data.parameters[OPF::GenrouParameters::Xqpp] = 0.25;
        data.parameters[OPF::GenrouParameters::Xl]   = 0.15;
        data.parameters[OPF::GenrouParameters::mva]  = MVA;
        return data;
      }

      /// Saturation coefficients 0.8 and 2.5, so the saturation is 0.1 at a flux of one
      static OPF::GenrouData<RealT, IdxT> saturatedGenrouData()
      {
        auto data                                    = genrouData();
        data.parameters[OPF::GenrouParameters::Ra]   = RA;
        data.parameters[OPF::GenrouParameters::Xd]   = 1.8;
        data.parameters[OPF::GenrouParameters::Xdpp] = 0.2;
        data.parameters[OPF::GenrouParameters::Xq]   = 1.7;
        data.parameters[OPF::GenrouParameters::S10]  = 0.1;
        data.parameters[OPF::GenrouParameters::S12]  = 0.4;
        return data;
      }

      /// No resistance and no saturation: |1 + j Xq (0.5)| = 1.25
      static OPF::GensalData<RealT, IdxT> gensalData()
      {
        OPF::GensalData<RealT, IdxT> data;
        data.id                                     = "1_1_gensal";
        data.ports[OPF::GensalPorts::bus]           = 1;
        data.parameters[OPF::GensalParameters::Ra]  = 0.0;
        data.parameters[OPF::GensalParameters::Xd]  = 2.5;
        data.parameters[OPF::GensalParameters::Xdp] = 0.5;
        data.parameters[OPF::GensalParameters::Xq]  = 1.5;
        data.parameters[OPF::GensalParameters::mva] = MVA;
        return data;
      }

      /// Saturation coefficients 0.8 and 2.5, so the saturation is 0.1 at a flux of one
      static OPF::GensalData<RealT, IdxT> saturatedGensalData()
      {
        auto data                                   = gensalData();
        data.parameters[OPF::GensalParameters::Ra]  = RA;
        data.parameters[OPF::GensalParameters::S10] = 0.1;
        data.parameters[OPF::GensalParameters::S12] = 0.4;
        return data;
      }

      /// No resistance: the field voltage is |1 + j 1.5 (0.5)| = 1.25
      static OPF::GenClassicalData<RealT, IdxT> genClassicalData()
      {
        OPF::GenClassicalData<RealT, IdxT> data;
        data.id                                           = "1_1_genclassical";
        data.ports[OPF::GenClassicalPorts::bus]           = 1;
        data.parameters[OPF::GenClassicalParameters::Ra]  = 0.0;
        data.parameters[OPF::GenClassicalParameters::Xdp] = 1.5;
        data.parameters[OPF::GenClassicalParameters::mva] = MVA;
        return data;
      }

      static OPF::GenClassicalData<RealT, IdxT> resistiveGenClassicalData()
      {
        auto data                                        = genClassicalData();
        data.parameters[OPF::GenClassicalParameters::Ra] = RA;
        return data;
      }

      static OPF::Converter::RegcaData<RealT, IdxT> regcaData()
      {
        using Parameter = OPF::Converter::RegcaParameters;

        OPF::Converter::RegcaData<RealT, IdxT> data;
        data.id                                     = "1_1_regca";
        data.ports[OPF::Converter::RegcaPorts::bus] = 1;
        data.parameters[Parameter::mva]             = MVA;
        data.parameters[Parameter::sL]              = true;
        data.parameters[Parameter::IL1]             = IL1;
        data.parameters[Parameter::VL1]             = VL1;
        data.parameters[Parameter::VA1]             = VA1;
        data.parameters[Parameter::Vhvmax]          = VHVMAX;
        return data;
      }

      static OPF::Exciter::SexsPtiData<RealT, IdxT> sexsPtiData()
      {
        using Parameter = OPF::Exciter::SexsPtiParameters;

        OPF::Exciter::SexsPtiData<RealT, IdxT> data;
        data.id                                         = "1_1_sexspti";
        data.ports[OPF::Exciter::SexsPtiPorts::bus]     = 1;
        data.signals[OPF::Exciter::SexsPtiSignals::efd] = 1;
        data.parameters[Parameter::K]                   = GAIN;
        data.parameters[Parameter::Efdmax]              = EFDMAX;
        data.parameters[Parameter::Efdmin]              = EFDMIN;
        return data;
      }

      static OPF::Governor::Tgov1Data<RealT, IdxT> tgov1Data()
      {
        using Parameter = OPF::Governor::Tgov1Parameters;

        OPF::Governor::Tgov1Data<RealT, IdxT> data;
        data.id                                          = "1_1_tgov1";
        data.signals[OPF::Governor::Tgov1Signals::pmech] = 0;
        data.parameters[Parameter::Trate]                = MVA;
        data.parameters[Parameter::R]                    = 0.05;
        data.parameters[Parameter::Pvmax]                = PVMAX;
        data.parameters[Parameter::Pvmin]                = PVMIN;
        return data;
      }

      /// Saturation points 1 and 2 with factors 0 and 0.25, so the coefficients are 1 and 0.5
      static OPF::Exciter::Ieeet1Data<RealT, IdxT> ieeet1Data()
      {
        using Parameter = OPF::Exciter::Ieeet1Parameters;

        OPF::Exciter::Ieeet1Data<RealT, IdxT> data;
        data.id                                        = "1_1_ieeet1";
        data.ports[OPF::Exciter::Ieeet1Ports::bus]     = 1;
        data.signals[OPF::Exciter::Ieeet1Signals::efd] = 1;
        data.parameters[Parameter::Ka]                 = KA;
        data.parameters[Parameter::Ke]                 = KE;
        data.parameters[Parameter::Vrmin]              = VRMIN;
        data.parameters[Parameter::Vrmax]              = VRMAX;
        data.parameters[Parameter::E1]                 = 1.0;
        data.parameters[Parameter::E2]                 = 2.0;
        data.parameters[Parameter::Se1]                = 0.0;
        data.parameters[Parameter::Se2]                = 0.25;
        return data;
      }

      /// Stored values
      static std::vector<RealT> values(const CooBufferT& entries)
      {
        return {entries.values.getData(), entries.values.getData() + entries.nnz};
      }

      /// Entries of each row
      static std::map<IdxT, DependencyMap> rowsOf(const EntryMap& entries)
      {
        std::map<IdxT, DependencyMap> rows;
        for (const auto& [coordinate, value] : entries)
        {
          rows[coordinate.first][coordinate.second] = value;
        }
        return rows;
      }

      /// Add `value` at the lower-triangle coordinate of (i, j)
      static void addEntry(EntryMap& hessian, IdxT i, IdxT j, RealT value)
      {
        hessian[{std::max(i, j), std::min(i, j)}] += value;
      }

      /// Add `weight` times the lower triangle of the outer product of `gradient`
      static void addOuterProduct(EntryMap& hessian, const DependencyMap& gradient, RealT weight)
      {
        for (const auto& [i, di] : gradient)
        {
          for (const auto& [j, dj] : gradient)
          {
            if (i >= j)
            {
              hessian[{i, j}] += weight * di * dj;
            }
          }
        }
      }

      /**
       * @brief Add the Hessian of \f$w_P P_k + w_Q Q_k\f$ for the current
       * \f$I_k = (g_{k1} + j b_{k1}) V_1 + (g_{k2} + j b_{k2}) V_2\f$
       *
       * \f$P_k + j Q_k = V_k I_k^*\f$ is bilinear in the voltages, so each
       * admittance adds a constant block. Local indices \f$2m\f$ and
       * \f$2m + 1\f$ hold the real and imaginary voltage of bus \f$m + 1\f$.
       *
       * @param[in] admittance - \f$g_{k1}, b_{k1}, g_{k2}, b_{k2}\f$
       */
      static void addPowerHessian(EntryMap&                   hessian,
                                  IdxT                        k,
                                  const std::array<RealT, 4>& admittance,
                                  RealT                       weight_p,
                                  RealT                       weight_q)
      {
        for (IdxT m = 0; m < 2; ++m)
        {
          const RealT g = admittance[2 * m];
          const RealT b = admittance[2 * m + 1];

          // Real and imaginary parts of the weighted admittance (w_P + j w_Q)(g + j b)
          const RealT re = weight_p * g - weight_q * b;
          const RealT im = weight_p * b + weight_q * g;

          addProduct(hessian, 2 * k, 2 * m, re);
          addProduct(hessian, 2 * k, 2 * m + 1, -im);
          addProduct(hessian, 2 * k + 1, 2 * m, im);
          addProduct(hessian, 2 * k + 1, 2 * m + 1, re);
        }
      }

      /// Add the Hessian of \f$c x_i x_j\f$
      static void addProduct(EntryMap& hessian, IdxT i, IdxT j, RealT c)
      {
        RealT scale = ONE<RealT>;
        if (i == j)
        {
          scale = TWO<RealT>;
        }
        addEntry(hessian, i, j, scale * c);
      }
    };
  } // namespace Testing
} // namespace GridKit
