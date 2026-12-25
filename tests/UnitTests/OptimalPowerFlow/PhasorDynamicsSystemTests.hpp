#pragma once

#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

#include <GridKit/AutomaticDifferentiation/DependencyTracking/Variable.hpp>
#include <GridKit/Model/OptimalPowerFlow/SystemModel.hpp>
#include <GridKit/Testing/Testing.hpp>
#include <GridKit/Utilities/MapFromCsr.hpp>

#include "TestHelpers.hpp"

namespace GridKit
{
  namespace Testing
  {
    using OPF::PhasorDynamics::GenrouParameters;
    using OPF::PhasorDynamics::GenrouSignals;

    /**
     * @brief Steady state of a two-bus PhasorDynamics case
     *
     * A machine at bus 1, the reference bus, and a load at bus 2.
     */
    class PhasorDynamicsSystemTests
    {
      using RealT     = double;
      using IdxT      = size_t;
      using VariableT = DependencyTracking::Variable;
      using SystemT   = OPF::SystemModel<RealT, IdxT>;
      using TrackedT  = OPF::SystemModel<VariableT, IdxT>;

    public:
      // The Jacobian entries reach 7.7 eps against dependency tracking for the saturated machine.
      static constexpr RealT kTol = static_cast<RealT>(32.0) * std::numeric_limits<RealT>::epsilon();

      /// One local signal for each unconnected port
      TestOutcome steadyState()
      {
        TestStatus success = true;

        auto data                                        = caseData();
        data.bus[1].parameters[OPF::BusParameters::Vmin] = 0.9;
        data.bus[1].parameters[OPF::BusParameters::Vmax] = 1.1;

        SystemT system(data);
        success *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }

        // Bus 1 Vr, Vi. Bus 2 Vr, Vi. Signals pmech, efd, speed. Machine P, Q, KSAT.
        constexpr std::array<RealT, 10> X{1.0, 0.0, 1.0, 0.0, 0.5, 1.55, 0.0, 0.5, 0.0, 0.0};

        // Bus 1 P, Q, VM2. Bus 2 P, Q, VM2. Branch S1, S2. Signals pmech, efd, speed. Machine SATURATION.
        constexpr std::array<RealT, 12> G{0.5, 0.0, 1.0, -0.5, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};

        success *= system.size() == X.size() && system.sizeConstraints() == G.size();
        if (!success)
        {
          return success.report(__func__);
        }

        const RealT* x       = system.x().getData();
        const RealT* x_lower = system.xLower().getData();
        const RealT* x_upper = system.xUpper().getData();

        const RealT* g_lower = system.gLower().getData();
        const RealT* g_upper = system.gUpper().getData();

        // A voltage starts flat
        success *= isEqual(x[0], 1.0) && isEqual(x[1], 0.0) && isEqual(x[2], 1.0) && isEqual(x[3], 0.0);
        success *= isEqual(g_lower[5], 0.9 * 0.9, kTol) && isEqual(g_upper[5], 1.1 * 1.1, kTol);

        // All variables are free before applying the input state
        for (IdxT j = 0; j < system.size(); ++j)
        {
          success *= std::isinf(x_lower[j]) && std::isinf(x_upper[j]);
        }

        // Each signal equals what the models add to it
        const auto& tag = system.tag();
        for (const IdxT i : std::array<IdxT, 3>{8, 9, 10})
        {
          success *= !tag[i] && isEqual(g_lower[i], 0.0) && isEqual(g_upper[i], 0.0);
        }

        auto*       machine = system.getGenrou("machine");
        const auto* load    = system.getLoad("load");
        system.getBus(1)->fixVariable(static_cast<IdxT>(OPF::BusInternalVariables::VR), 1.0);
        system.getBus(1)->fixVariable(static_cast<IdxT>(OPF::BusInternalVariables::VI), 0.0);
        machine->getSignal(GenrouSignals::pmech)->fixVariable(0, 0.5);
        success *= throws<std::invalid_argument>([&]()
                                                 { machine->getSignal(GenrouSignals::pmech)->fixVariable(0, 0.6); });
        success *= throws<std::invalid_argument>([&]()
                                                 { system.getBus(2)->fixVariable(0, std::numeric_limits<RealT>::quiet_NaN()); });
        success *= isEqual(x_lower[0], 1.0) && isEqual(x_upper[0], 1.0);
        success *= isEqual(x_lower[1], 0.0) && isEqual(x_upper[1], 0.0);
        success *= std::isinf(x_lower[2]) && std::isinf(x_upper[2]);
        success *= isEqual(x_lower[4], 0.5) && isEqual(x_upper[4], 0.5);

        setVariables(system, X);
        success *= system.evaluateConstraints() == 0;
        for (size_t i = 0; i < G.size(); ++i)
        {
          success *= isEqual(system.g().getData()[i], G[i], kTol);
        }

        const auto [load_ir, load_ii]        = system.getBus(2)->current(load->P(), load->Q());
        const auto [machine_ir, machine_ii]  = system.getBus(1)->current(machine->P(), machine->Q());
        success                             *= isEqual(load_ir, -0.5, kTol) && isEqual(load_ii, 0.0, kTol);
        success                             *= isEqual(machine_ir, 0.5, kTol) && isEqual(machine_ii, 0.0, kTol);
        success                             *= isEqual(machine->getSignal(GenrouSignals::pmech)->value(), 0.5, kTol);
        success                             *= isEqual(machine->getSignal(GenrouSignals::efd)->value(), 1.55, kTol);
        success                             *= isEqual(machine->getSignal(GenrouSignals::speed)->value(), 0.0, kTol);

        // At a non-unit voltage the load still draws 0.5 p.u. of active power.
        auto point = X;
        point[2]   = 0.8;
        point[3]   = -0.4;
        setVariables(system, point);
        success             *= system.evaluateConstraints() == 0;
        const auto [ir, ii]  = system.getBus(2)->current(load->P(), load->Q());
        success             *= isEqual(ir, -0.5, kTol) && isEqual(ii, 0.25, kTol);

        point[2] = point[3] = 0.0;
        setVariables(system, point);
        success *= system.evaluateConstraints() == 0;
        success *= throws<std::invalid_argument>([&]()
                                                 { system.getBus(2)->current(load->P(), load->Q()); });

        return success.report(__func__);
      }

      /// A machine out of service adds no power to its bus
      TestOutcome outOfService()
      {
        TestStatus success = true;

        auto data                                               = caseData();
        data.genrou[0].parameters[GenrouParameters::in_service] = false;

        SystemT system(data);
        success *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }

        // Bus 1 Vr, Vi. Bus 2 Vr, Vi. Signals pmech, efd, speed. Machine P, Q, KSAT.
        constexpr std::array<RealT, 10> X{1.0, 0.0, 1.0, 0.0, 0.0, 1.0, 0.0, 0.5, 0.1, 0.0};

        // Bus 1 P, Q. Signals pmech, efd at the open-circuit voltage.
        setVariables(system, X);
        success *= system.evaluateConstraints() == 0;
        for (const IdxT i : std::array<IdxT, 4>{0, 1, 8, 9})
        {
          success *= isEqual(system.g().getData()[i], 0.0, kTol);
        }

        const auto* machine  = system.getGenrou("machine");
        const auto [ir, ii]  = system.getBus(1)->current(machine->P(), machine->Q());
        success             *= isEqual(ir, 0.0, kTol) && isEqual(ii, 0.0, kTol);
        success             *= system.evaluateObjective() == 0 && isEqual(system.f(), 0.0);
        success             *= throws<std::invalid_argument>([&]()
                                                 { system.getGenrou("machine")->fixVariable(0, 0.5); });

        return success.report(__func__);
      }

      /// Reject unknown signals, multiple sources and duplicate signal numbers
      TestOutcome unsupported()
      {
        TestStatus success = true;

        auto unknown = saturatedCaseData();
        unknown.signal.pop_back();
        success *= !SystemT(unknown).verify().passed();

        // Two machines cannot both set a signal
        auto shared = saturatedCaseData();
        shared.genrou.push_back(shared.genrou[0]);
        shared.genrou[1].id  = "second machine";
        success             *= !SystemT(shared).verify().passed();
        shared.genrou[1].signals.erase(GenrouSignals::pmech);
        shared.genrou[1].signals.erase(GenrouSignals::efd);
        success *= SystemT(shared).verify().passed();

        auto duplicate      = saturatedCaseData();
        duplicate.signal[2] = PMECH_SIGNAL;
        duplicate.genrou[0].signals.erase(GenrouSignals::speed);
        success *= !SystemT(duplicate).verify().passed();

        auto incompatible                                     = saturatedCaseData();
        incompatible.genrou[0].signals[GenrouSignals::speed]  = PMECH_SIGNAL;
        success                                              *= !SystemT(incompatible).verify().passed();

        auto  mixed                                = caseData();
        auto& generator                            = mixed.generator.emplace_back();
        generator.id                               = "generator";
        generator.ports[OPF::GeneratorPorts::bus]  = 1;
        success                                   *= !SystemT(mixed).verify().passed();

        auto invalid                                         = caseData();
        invalid.va_base                                      = 0.0;
        success                                             *= !SystemT(invalid).verify().passed();
        invalid.va_base                                      = 100.0e6;
        invalid.genrou[0].parameters[GenrouParameters::S10]  = -0.1;
        success                                             *= !SystemT(invalid).verify().passed();

        return success.report(__func__);
      }

      /// Enzyme Jacobian equals the dependency-tracking Jacobian
      TestOutcome jacobian()
      {
        TestStatus success = true;

        const auto data = saturatedCaseData();

        SystemT system(data);
        success *= system.allocate() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        for (auto* matrix : {system.getCsrJacobian(), system.getCsrHessian()})
        {
          for (IdxT i = 0; i < matrix->getNnz(); ++i)
          {
            success *= std::isfinite(matrix->getValues()[i]);
          }
        }
        success *= system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        setVariables(system, SATURATED_POINT);
        success *= system.evaluateJacobian() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        const auto enzyme = MapFromCsr(system.getCsrJacobian());

        TrackedT tracked(data);
        success *= tracked.allocate() == 0 && tracked.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        setVariables(tracked, SATURATED_POINT);
        success *= tracked.evaluateJacobian() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        const auto dependencies = MapFromCsr(tracked.getCsrJacobian());

        success *= enzyme.size() == dependencies.size();
        if (!success)
        {
          return success.report(__func__);
        }
        for (IdxT i = 0; i < enzyme.size(); ++i)
        {
          success *= isEqual(enzyme[i], dependencies[i], kTol);
        }

        return success.report(__func__);
      }

      /// Gradient and Hessian equal those of the dependency-tracking Lagrangian
      TestOutcome hessian()
      {
        TestStatus success = true;

        /// Voltage and power step of the central differences [p.u.]
        constexpr RealT STEP = 1.0e-4;
        constexpr RealT TOL  = 1.0e-6;
        constexpr RealT SIGMA{0.7};

        const auto data = saturatedCaseData();

        SystemT  system(data);
        TrackedT tracked(data);
        success *= system.allocate() == 0 && system.initialize() == 0;
        success *= tracked.allocate() == 0 && tracked.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }

        std::vector<RealT> lambda(system.sizeConstraints());
        for (IdxT i = 0; i < lambda.size(); ++i)
        {
          lambda[i] = 0.1 * static_cast<RealT>(i + 1);
        }

        // Gradient of the Lagrangian with the objective weight `sigma` at `x`
        const auto gradient = [&](const auto& x, RealT sigma, const std::vector<RealT>& multipliers)
        {
          std::vector<RealT> result(x.size(), 0.0);
          setVariables(tracked, x);
          success *= tracked.evaluateObjective() == 0 && tracked.evaluateConstraints() == 0;
          for (const auto& [j, value] : tracked.f().getDependencies())
          {
            result[j] += sigma * value;
          }
          for (IdxT i = 0; i < multipliers.size(); ++i)
          {
            for (const auto& [j, value] : tracked.g().getData()[i].getDependencies())
            {
              result[j] += multipliers[i] * value;
            }
          }
          return result;
        };

        setVariables(system, SATURATED_POINT);
        setMultipliers(system, lambda);
        success *= system.evaluateGradient() == 0 && system.evaluateHessian(SIGMA) == 0;
        if (!success)
        {
          return success.report(__func__);
        }

        const auto objective = gradient(SATURATED_POINT, 1.0, {});
        const auto hessian   = MapFromCsr(system.getCsrHessian());
        for (IdxT j = 0; j < system.size(); ++j)
        {
          success *= isEqual(system.gradient().getData()[j], objective[j], kTol);

          auto x           = SATURATED_POINT;
          x[j]             = SATURATED_POINT[j] + STEP;
          const auto upper = gradient(x, SIGMA, lambda);
          x[j]             = SATURATED_POINT[j] - STEP;
          const auto lower = gradient(x, SIGMA, lambda);

          // Lower triangle
          for (IdxT i = j; i < system.size(); ++i)
          {
            RealT      value = 0.0;
            const auto entry = hessian[i].find(j);
            if (entry != hessian[i].end())
            {
              value = entry->second;
            }
            success *= isEqual(value, (upper[i] - lower[i]) / (2.0 * STEP), TOL);
          }
        }

        return success.report(__func__);
      }

      /// The saturated machine supplies the load and its winding losses
      TestOutcome atRest()
      {
        TestStatus success = true;

        auto data                                           = saturatedCaseData();
        data.va_base                                        = 200.0e6;
        data.genrou[0].parameters[GenrouParameters::mva]    = 100.0;
        data.branch[0].parameters[OPF::BranchParameters::X] = 0.4;
        data.load[0].parameters[OPF::LoadParameters::P]     = 0.7;
        data.load[0].parameters[OPF::LoadParameters::Q]     = -0.1;
        data.genrou[0].parameters[GenrouParameters::Ra]     = 0.01;

        SystemT system(data);
        success *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }

        // Bus 1 Vr, Vi. Bus 2 Vr, Vi. Signals pmech, efd, speed. Machine P, Q, KSAT.
        // Machine current is (1.4, -0.2) on 100 MVA and (0.7, -0.1) on 200 MVA.
        constexpr std::array<RealT, 10> X{1.0, 0.0, 0.96, -0.28, 0.71, 2.3560482955676085, 0.0, 0.7, 0.1, 0.25514336986991076};
        setVariables(system, X);
        success *= system.evaluateConstraints() == 0;
        for (IdxT i = 0; i < system.sizeConstraints(); ++i)
        {
          success *= system.tag()[i] || isEqual(system.g().getData()[i], 0.0, kTol);
        }

        const auto* load                     = system.getLoad("load");
        const auto* machine                  = system.getGenrou("machine");
        const auto [load_ir, load_ii]        = system.getBus(2)->current(load->P(), load->Q());
        const auto [machine_ir, machine_ii]  = system.getBus(1)->current(machine->P(), machine->Q());
        success                             *= isEqual(load_ir, -0.7, kTol) && isEqual(load_ii, 0.1, kTol);
        success                             *= isEqual(machine_ir, 0.7, kTol) && isEqual(machine_ii, -0.1, kTol);
        success                             *= system.evaluateObjective() == 0 && isEqual(system.f(), 1.0, kTol);

        return success.report(__func__);
      }

    private:
      static constexpr IdxT PMECH_SIGNAL = 0;
      static constexpr IdxT EFD_SIGNAL   = 1;
      static constexpr IdxT SPEED_SIGNAL = 2;

      /// Bus 1 Vr, Vi. Bus 2 Vr, Vi. Signals pmech, efd, speed. Machine P, Q, KSAT.
      static constexpr std::array<RealT, 10> SATURATED_POINT{1.02, 0.05, 0.97, -0.07, 0.4, 1.5, 0.0, 0.4, -0.15, 0.2};

      /// Saturated machine with its signal ports connected to signals of the case
      static OPF::SystemModelData<> saturatedCaseData()
      {
        auto data                                        = caseData();
        data.genrou[0].parameters[GenrouParameters::S10] = 0.1;
        data.genrou[0].parameters[GenrouParameters::S12] = 0.4;
        data.genrou[0].signals[GenrouSignals::pmech]     = PMECH_SIGNAL;
        data.genrou[0].signals[GenrouSignals::efd]       = EFD_SIGNAL;
        data.genrou[0].signals[GenrouSignals::speed]     = SPEED_SIGNAL;
        data.signal                                      = {PMECH_SIGNAL, EFD_SIGNAL, SPEED_SIGNAL};

        return data;
      }

      static OPF::SystemModelData<> caseData()
      {
        OPF::SystemModelData<> data;
        data.bus.resize(2);
        data.bus[0].number = 1;
        data.bus[1].number = 2;

        auto& branch                                = data.branch.emplace_back();
        branch.id                                   = "branch";
        branch.ports[OPF::BranchPorts::bus1]        = 1;
        branch.ports[OPF::BranchPorts::bus2]        = 2;
        branch.parameters[OPF::BranchParameters::X] = 0.1;

        auto& load                              = data.load.emplace_back();
        load.id                                 = "load";
        load.ports[OPF::LoadPorts::bus]         = 2;
        load.parameters[OPF::LoadParameters::P] = 0.5;
        load.parameters[OPF::LoadParameters::Q] = 0.0;

        auto& machine                                        = data.genrou.emplace_back();
        machine.id                                           = "machine";
        machine.ports[OPF::PhasorDynamics::GenrouPorts::bus] = 1;
        machine.parameters[GenrouParameters::Ra]             = 0.0;
        machine.parameters[GenrouParameters::Xd]             = 1.25;
        machine.parameters[GenrouParameters::Xdpp]           = 0.25;
        machine.parameters[GenrouParameters::Xq]             = 0.75;
        machine.parameters[GenrouParameters::Xqpp]           = 0.25;
        machine.parameters[GenrouParameters::mva]            = 50.0;
        return data;
      }
    };
  } // namespace Testing
} // namespace GridKit
