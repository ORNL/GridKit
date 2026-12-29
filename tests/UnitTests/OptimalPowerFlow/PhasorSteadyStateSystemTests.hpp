#pragma once

#include <array>
#include <cmath>
#include <limits>
#include <memory>
#include <stdexcept>
#include <utility>
#include <vector>

#include <GridKit/AutomaticDifferentiation/DependencyTracking/Variable.hpp>
#include <GridKit/Model/OptimalPowerFlow/Load/Load.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Machine/GENROU/Genrou.hpp>
#include <GridKit/Model/OptimalPowerFlow/SystemModel.hpp>
#include <GridKit/Testing/Testing.hpp>
#include <GridKit/Utilities/MapFromCsr.hpp>

#include "TestHelpers.hpp"

namespace GridKit
{
  namespace Testing
  {
    using OPF::PhasorSteadyState::Genrou;
    using OPF::PhasorSteadyState::GenrouInternalVariables;
    using OPF::PhasorSteadyState::GenrouParameters;
    using OPF::PhasorSteadyState::GenrouPorts;
    using OPF::PhasorSteadyState::GenrouSignalInputs;
    using OPF::PhasorSteadyState::GenrouSignalOutputs;

    /**
     * @brief Steady state of a two-bus PhasorDynamics case
     *
     * A machine at bus 1, the reference bus, and a load at bus 2.
     */
    class PhasorSteadyStateSystemTests
    {
      using RealT     = double;
      using IdxT      = size_t;
      using VariableT = DependencyTracking::Variable;
      using SystemT   = OPF::SystemModel<RealT, IdxT>;
      using TrackedT  = OPF::SystemModel<VariableT, IdxT>;

    public:
      // The Jacobian entries reach 7.7 eps against dependency tracking for the
      // saturated machine.
      static constexpr RealT kTol =
          static_cast<RealT>(32.0) * std::numeric_limits<RealT>::epsilon();

      /// An open signal input is a variable of the system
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

        // Machine OMEGA, P, Q, KSAT. Inputs pmech, efd. Bus 1 Vr, Vi. Bus 2 Vr, Vi.
        constexpr std::array<RealT, 10> X{
            0.0, 0.5, 0.0, 0.0, 0.5, 1.55, 1.0, 0.0, 1.0, 0.0};

        // Branch S1, S2. Machine SYNCHRONOUS, MECHANICAL, FIELD, SATURATION.
        // Bus 1 P, Q, VM2. Bus 2 P, Q, VM2.
        constexpr std::array<RealT, 12> G{
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.5, 0.0, 1.0, -0.5, 0.0, 1.0};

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
        success *= isEqual(x[6], 1.0) && isEqual(x[7], 0.0) && isEqual(x[8], 1.0)
                   && isEqual(x[9], 0.0);
        success *= isEqual(g_lower[11], 0.9 * 0.9, kTol)
                   && isEqual(g_upper[11], 1.1 * 1.1, kTol);

        // All variables are free before applying the input state
        for (IdxT j = 0; j < system.size(); ++j)
        {
          success *= std::isinf(x_lower[j]) && std::isinf(x_upper[j]);
        }

        // The machine is at rest
        const auto& tag = system.tag();
        for (const IdxT i : std::array<IdxT, 4>{2, 3, 4, 5})
        {
          success *= !tag[i] && isEqual(g_lower[i], 0.0) && isEqual(g_upper[i], 0.0);
        }

        const auto* machine  = system.getDevice<Genrou>("machine");
        const auto* load     = system.getDevice<OPF::Load>("load");
        auto*       bus      = system.getBus(1);
        const auto  VR       = static_cast<IdxT>(OPF::BusInternalVariables::VR);
        const auto  VI       = static_cast<IdxT>(OPF::BusInternalVariables::VI);
        success             *= bus->fixVariable(VR, 1.0) == 0;
        success             *= bus->fixVariable(VI, 0.0) == 0;
        success             *= machine->signalIndex(GenrouSignalOutputs::speed) == 0;
        success             *= machine->signalIndex(GenrouSignalInputs::pmech) == 4;
        success             *= machine->signalIndex(GenrouSignalInputs::efd) == 5;
        success             *= system.fixVariable(4, 0.5) == 0;
        success             *= system.fixVariable(4, 0.6) != 0;
        success             *= system.fixVariable(system.size(), 0.0) != 0;
        const RealT nan      = std::numeric_limits<RealT>::quiet_NaN();
        success             *= system.getBus(2)->fixVariable(VR, nan) != 0;
        success             *= isEqual(x[4], 0.0);
        success             *= isEqual(x_lower[6], 1.0) && isEqual(x_upper[6], 1.0);
        success             *= isEqual(x_lower[7], 0.0) && isEqual(x_upper[7], 0.0);
        success             *= std::isinf(x_lower[8]) && std::isinf(x_upper[8]);
        success             *= isEqual(x_lower[4], 0.5) && isEqual(x_upper[4], 0.5);

        setVariables(system, X);
        success *= system.evaluateConstraints() == 0;
        for (size_t i = 0; i < G.size(); ++i)
        {
          success *= isEqual(system.g().getData()[i], G[i], kTol);
        }

        const auto demand = system.getBus(2)->current(load->P(), load->Q());
        const auto source = bus->current(machine->P(), machine->Q());

        success *= isEqual(demand.ir, -0.5, kTol) && isEqual(demand.ii, 0.0, kTol);
        success *= isEqual(source.ir, 0.5, kTol) && isEqual(source.ii, 0.0, kTol);

        // At a non-unit voltage the load still draws 0.5 p.u. of active power.
        auto point = X;
        point[8]   = 0.8;
        point[9]   = -0.4;
        setVariables(system, point);
        success            *= system.evaluateConstraints() == 0;
        const auto current  = system.getBus(2)->current(load->P(), load->Q());

        success *= isEqual(current.ir, -0.5, kTol) && isEqual(current.ii, 0.25, kTol);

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

        // Machine OMEGA, P, Q, KSAT. Inputs pmech, efd. Bus 1 Vr, Vi. Bus 2 Vr, Vi.
        constexpr std::array<RealT, 10> X{
            0.0, 0.5, 0.1, 0.0, 0.0, 1.0, 1.0, 0.0, 1.0, 0.0};

        // Machine at the open-circuit voltage. Bus 1 P, Q.
        setVariables(system, X);
        success *= system.evaluateConstraints() == 0;
        for (const IdxT i : std::array<IdxT, 6>{2, 3, 4, 5, 6, 7})
        {
          success *= isEqual(system.g().getData()[i], 0.0, kTol);
        }

        auto*      machine = system.getDevice<Genrou>("machine");
        const auto current = system.getBus(1)->current(machine->P(), machine->Q());

        success      *= isEqual(current.ir, 0.0, kTol) && isEqual(current.ii, 0.0, kTol);
        success      *= system.evaluateObjective() == 0 && isEqual(system.f(), 0.0);
        const auto P  = static_cast<IdxT>(GenrouInternalVariables::P);
        success      *= machine->fixVariable(P, 0.5) != 0;

        return success.report(__func__);
      }

      /// Two readers share a column with a source between them in device order.
      TestOutcome signals()
      {
        TestStatus success = true;

        constexpr IdxT NUMBER = 7;

        auto data = caseData();
        data.genrou.push_back(data.genrou[0]);
        data.genrou[1].id                                       = "source";
        data.genrou[0].signal_inputs[GenrouSignalInputs::pmech] = NUMBER;
        data.genrou.push_back(data.genrou[0]);
        data.genrou[2].id = "second reader";

        // No source, one source, two sources
        success *= throws<std::invalid_argument>([&]()
                                                 { SystemT system(data); });

        data.genrou[1].signal_outputs[GenrouSignalOutputs::speed] = NUMBER;

        SystemT system(data);
        success *= system.verify().passed();
        success *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }

        // Twelve machine variables, four open inputs, and four bus variables.
        success *= system.size() == 20 && system.sizeConstraints() == 20;

        const auto* source           = system.getDevice<Genrou>("source");
        const IdxT  column           = source->signalIndex(GenrouSignalOutputs::speed);
        system.x().getData()[column] = 0.25;
        system.x().setDataUpdated();
        for (const auto* id : {"machine", "second reader"})
        {
          auto* reader  = system.getDevice<Genrou>(id);
          success      *= reader->signalIndex(GenrouSignalInputs::pmech) == column;
          success      *= isEqual(
              reader->getPorts().in[GenrouSignalInputs::pmech].readSignal(), 0.25);
        }

        // Both mechanical power residuals read the same column.
        success             *= system.evaluateConstraints() == 0;
        success             *= system.evaluateJacobian() == 0;
        const auto jacobian  = MapFromCsr(system.getCsrJacobian());
        for (const IdxT row : std::array<IdxT, 2>{3, 11})
        {
          success *= isEqual(system.g().getData()[row], -0.25);
          success *= isEqual(jacobian[row].at(column), -1.0);
        }

        data.genrou[0].signal_outputs[GenrouSignalOutputs::speed] = NUMBER;

        success *= throws<std::invalid_argument>([&]()
                                                 { SystemT shared(data); });

        return success.report(__func__);
      }

      TestOutcome unsupported()
      {
        TestStatus success = true;

        auto  mixed                                = caseData();
        auto& generator                            = mixed.generator.emplace_back();
        generator.id                               = "generator";
        generator.ports[OPF::GeneratorPorts::bus]  = 1;
        success                                   *= !SystemT(mixed).verify().passed();

        auto invalid    = caseData();
        invalid.va_base = 0.0;

        success *= !SystemT(invalid).verify().passed();

        invalid.va_base                                     = 100.0e6;
        invalid.genrou[0].parameters[GenrouParameters::S10] = -0.1;

        success *= !SystemT(invalid).verify().passed();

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
        const auto gradient =
            [&](const auto& x, RealT sigma, const std::vector<RealT>& multipliers)
        {
          std::vector<RealT> result(x.size(), 0.0);
          setVariables(tracked, x);
          success *=
              tracked.evaluateObjective() == 0 && tracked.evaluateConstraints() == 0;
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

      /// A machine added by hand contributes to the bus balances on the system base.
      TestOutcome addMachine()
      {
        TestStatus success = true;
        const auto data    = caseData();
        SystemT    system;
        system.setSystemBase(200.0e6);
        system.addBus(std::make_unique<OPF::Bus<RealT, IdxT>>(data.bus[0]));

        auto  machine  = std::make_unique<Genrou<RealT, IdxT>>(data.genrou[0]);
        auto& bus      = *system.getBus(1);
        success       *= machine->connect(0, bus) == 0;
        success       *= machine->connect(0, bus, {0, 1}) != 0; // Would add Q to VM2
        system.addDevice(std::move(machine));
        success *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }

        // At unit voltage the 50 MVA machine contributes P^2 times the
        // ratio of system base to machine base.
        constexpr std::array<RealT, 8> X{0.0, 0.5, 0.0, 0.0, 0.5, 1.0, 1.0, 0.0};
        setVariables(system, X);
        success *= system.evaluateObjective() == 0 && isEqual(system.f(), 1.0, kTol);
        system.setSystemBase(100.0e6);
        success *= system.evaluateObjective() == 0 && isEqual(system.f(), 0.5, kTol);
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

        // Machine current is (1.4, -0.2) on 100 MVA and (0.7, -0.1) on 200 MVA.
        constexpr std::array<RealT, 10> X{
            0.0,
            0.7,
            0.1,
            0.25514336986991076, // OMEGA, P, Q, KSAT
            0.71,
            2.3560482955676085, // pmech, efd
            1.0,
            0.0,
            0.96,
            -0.28}; // Bus voltages
        setVariables(system, X);
        success *= system.evaluateConstraints() == 0;
        for (IdxT i = 0; i < system.sizeConstraints(); ++i)
        {
          success *= system.tag()[i] || isEqual(system.g().getData()[i], 0.0, kTol);
        }

        const auto* load    = system.getDevice<OPF::Load>("load");
        const auto* machine = system.getDevice<Genrou>("machine");
        const auto  demand  = system.getBus(2)->current(load->P(), load->Q());
        const auto  source  = system.getBus(1)->current(machine->P(), machine->Q());

        success *= isEqual(demand.ir, -0.7, kTol) && isEqual(demand.ii, 0.1, kTol);
        success *= isEqual(source.ir, 0.7, kTol) && isEqual(source.ii, -0.1, kTol);
        success *= system.evaluateObjective() == 0 && isEqual(system.f(), 1.0, kTol);

        return success.report(__func__);
      }

    private:
      /// Machine OMEGA, P, Q, KSAT. Inputs pmech, efd. Bus 1 Vr, Vi. Bus 2 Vr, Vi.
      static constexpr std::array<RealT, 10> SATURATED_POINT{
          0.0, 0.4, -0.15, 0.2, 0.4, 1.5, 1.02, 0.05, 0.97, -0.07};

      static OPF::SystemModelData<> saturatedCaseData()
      {
        auto data                                        = caseData();
        data.genrou[0].parameters[GenrouParameters::S10] = 0.1;
        data.genrou[0].parameters[GenrouParameters::S12] = 0.4;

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

        auto& machine                              = data.genrou.emplace_back();
        machine.id                                 = "machine";
        machine.ports[GenrouPorts::bus]            = 1;
        machine.parameters[GenrouParameters::Ra]   = 0.0;
        machine.parameters[GenrouParameters::Xd]   = 1.25;
        machine.parameters[GenrouParameters::Xdpp] = 0.25;
        machine.parameters[GenrouParameters::Xq]   = 0.75;
        machine.parameters[GenrouParameters::Xqpp] = 0.25;
        machine.parameters[GenrouParameters::mva]  = 50.0;
        return data;
      }
    };
  } // namespace Testing
} // namespace GridKit
