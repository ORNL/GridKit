#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <memory>
#include <numbers>
#include <stdexcept>
#include <type_traits>
#include <utility>

#include <GridKit/Model/OptimalPowerFlow/Branch/Branch.hpp>
#include <GridKit/Model/OptimalPowerFlow/Bus/CurrentInjection.hpp>
#include <GridKit/Model/OptimalPowerFlow/Load/Load.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/Tgov1/Tgov1.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GenClassical/GenClassical.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModel.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModelData.hpp>
#include <GridKit/Model/SteadyState.hpp>
#include <GridKit/Utilities/MapFromCsr.hpp>

#include "TestHelpers.hpp"

namespace GridKit
{
  namespace Testing
  {
    namespace PD = GridKit::PhasorDynamics;

    /// An OPF generator at bus 1 and a classical machine with TGOV1 at bus 2
    /// supply a constant-power load through a lossless line.
    class SteadyStateTests
    {
      using SystemT  = OPF::SystemModel<double, size_t>;
      using DataT    = PD::SystemModelData<>;
      using Machine  = Model::SteadyState<PD::GenClassical<double, size_t>>;
      using Governor = Model::SteadyState<PD::Governor::Tgov1<double, size_t>>;

      static_assert(Machine::NUM_PORT_VARIABLES == std::array<size_t, 3>{2, 1, 1});
      static_assert(Governor::NUM_PORT_VARIABLES == std::array<size_t, 2>{1, 1});

      static constexpr double FREQ_BASE  = 50.0;
      static constexpr double VA_BASE    = 120.0e6;
      static constexpr double X          = 0.2;
      static constexpr double LOAD_P     = 1.0;
      static constexpr double LOAD_Q     = 0.2;
      static constexpr double R          = 0.05;
      static constexpr double PM_TARGET  = 0.6;
      static constexpr double EFD_TARGET = 1.05;
      static constexpr double ALPHA      = 2.0;
      static constexpr double BETA       = 3.0;
      static constexpr double SIGMA      = 1.7;

      // Buses, OPF generator, machine, governor, free inputs.
      enum Column : size_t
      {
        VR1,
        VI1,
        VR2,
        VI2,
        P,
        Q,
        DELTA,
        OMEGA,
        TE,
        IR,
        II,
        XTURB,
        PV,
        PM,
        PREF,
        EFD
      };

      enum Row : size_t
      {
        BUS1_P,
        BUS1_Q,
        BUS1_VM2,
        BUS2_P,
        BUS2_Q,
        BUS2_VM2,
        LINE_S1,
        LINE_S2,
        MACHINE_DELTA,
        MACHINE_OMEGA,
        MACHINE_TE,
        MACHINE_IR,
        MACHINE_II,
        GOVERNOR_XTURB,
        GOVERNOR_PV,
        GOVERNOR_PM,
        NUM_CONSTRAINTS
      };

      static constexpr std::array POINT{
          1.02, 0.01, 0.99, -0.04, 0.35, 0.12, 0.08, 0.002, 0.33, 0.65, -0.1, 0.41, 0.42, 0.64, 0.034, 1.04};

      static DataT::GenClassicalDataT machineData()
      {
        DataT::GenClassicalDataT data;
        data.parameters[PD::GenClassicalParameters::mva] = 200.0;
        return data;
      }

      static DataT::Tgov1DataT governorData()
      {
        DataT::Tgov1DataT data;
        data.parameters[PD::Governor::Tgov1Parameters::Trate] = 150.0;
        data.parameters[PD::Governor::Tgov1Parameters::R]     = R;
        data.parameters[PD::Governor::Tgov1Parameters::Pvmin] = 0.1;
        data.parameters[PD::Governor::Tgov1Parameters::Pvmax] = 0.9;
        return data;
      }

      /// The two free inputs and their contribution to the test objective.
      class Controls final : public OPF::Component<double, size_t>
      {
      public:
        enum class InternalVariablesT : size_t
        {
          PREF,
          EFD
        };

        using ExternalVariablesT   = Utilities::EmptyEnum;
        using InternalConstraintsT = Utilities::EmptyEnum;
        using ExternalConstraintsT = Utilities::EmptyEnum;

        static constexpr std::array<size_t, 0> NUM_PORT_VARIABLES{};
        static constexpr std::array<size_t, 0> NUM_PORT_CONSTRAINTS{};

        Controls()
          : Component(std::type_identity<Controls>{}, "controls")
        {
        }

        Model::ConfigurationChecks verify() const override
        {
          return {};
        }

        int initialize() override
        {
          x_.getData()[0] = R * PM_TARGET;
          x_.getData()[1] = EFD_TARGET;
          return 0;
        }

        [[gnu::always_inline]] double objective(const double* u, const double*) const override
        {
          const double p = u[0] / R - PM_TARGET;
          const double e = u[1] - EFD_TARGET;
          return 0.5 * BETA * (p * p + e * e);
        }

        int evaluateGradient() override;
        int evaluateHessian(double sigma) override;
      };

    public:
      SystemT system()
      {
        using Bus = OPF::BusParameters;
        const OPF::BusData<double, size_t>       first{1, {{Bus::reference, true}, {Bus::Vmin, 0.95}, {Bus::Vmax, 1.05}}};
        const OPF::BusData<double, size_t>       second{2, {{Bus::Vmin, 0.95}, {Bus::Vmax, 1.05}}};
        const OPF::BranchData<double, size_t>    line{"line", {{OPF::BranchParameters::X, X}}, {}};
        const OPF::GeneratorData<double, size_t> dispatch{"generator", {{OPF::GeneratorParameters::c2, 0.5 * ALPHA}}, {}};
        const OPF::LoadData<double, size_t>      demand{"load", {{OPF::LoadParameters::P, LOAD_P}, {OPF::LoadParameters::Q, LOAD_Q}}, {}};

        auto bus1      = std::make_unique<OPF::Bus<double, size_t>>(first);
        auto bus2      = std::make_unique<OPF::Bus<double, size_t>>(second);
        auto branch    = std::make_unique<OPF::Branch<double, size_t>>(line);
        auto generator = std::make_unique<OPF::Generator<double, size_t>>(dispatch);
        auto load      = std::make_unique<OPF::Load<double, size_t>>(demand);
        auto machine   = std::make_unique<Machine>("machine", machineData(), FREQ_BASE, VA_BASE);
        auto governor  = std::make_unique<Governor>("governor", governorData(), FREQ_BASE, VA_BASE);
        auto injection = std::make_unique<OPF::CurrentInjection<double, size_t>>("terminal");
        auto controls  = std::make_unique<Controls>();

        constexpr auto omega = static_cast<size_t>(Machine::InternalVariablesT::OMEGA);
        constexpr auto ir    = static_cast<size_t>(Machine::InternalVariablesT::IR);
        constexpr auto pm    = static_cast<size_t>(Governor::InternalVariablesT::PM);
        constexpr auto pref  = static_cast<size_t>(Controls::InternalVariablesT::PREF);
        constexpr auto efd   = static_cast<size_t>(Controls::InternalVariablesT::EFD);

        if (branch->connect(0, *bus1) != 0
            || branch->connect(1, *bus2) != 0
            || generator->connect(0, *bus1) != 0
            || load->connect(0, *bus2) != 0
            || machine->connect(0, *bus2) != 0
            || machine->connect(1, *governor, {pm, 0}) != 0
            || machine->connect(2, *controls, {efd, 0}) != 0
            || governor->connect(0, *machine, {omega, 0}) != 0
            || governor->connect(1, *controls, {pref, 0}) != 0
            || injection->connect(0, *bus2) != 0
            || injection->connect(1, *machine, {ir, 0}) != 0)
        {
          throw std::runtime_error("Failed to connect the two-bus system");
        }
        return makeSystem<double>(
            std::move(bus1),
            std::move(bus2),
            std::move(branch),
            std::move(generator),
            std::move(load),
            std::move(machine),
            std::move(governor),
            std::move(injection),
            std::move(controls));
      }

      TestOutcome currentInjection()
      {
        auto       model    = system();
        TestStatus success  = model.allocate() == 0 && model.initialize() == 0;
        success            *= model.size() == POINT.size() && model.sizeConstraints() == NUM_CONSTRAINTS;
        if (!success)
        {
          return success.report(__func__);
        }

        // Equal bus voltages give zero line flow. V = 0.6 + j0.8 and
        // I = 2 + j give P = 2 and Q = 1 at the machine terminal.
        auto x = POINT;
        x[VR1] = x[VR2] = 0.6;
        x[VI1] = x[VI2] = 0.8;
        x[IR]           = 2.0;
        x[II]           = 1.0;
        setVariables(model, x);
        success *= model.evaluateConstraints() == 0;
        success *= isEqual(model.g().getData()[BUS2_P], 2.0 - LOAD_P);
        success *= isEqual(model.g().getData()[BUS2_Q], 1.0 - LOAD_Q);
        success *= model.xLower().getData()[PV] == 0.1 && model.xUpper().getData()[PV] == 0.9;

        std::array<double, NUM_CONSTRAINTS> lambda{};
        lambda[BUS2_P] = 2.0;
        lambda[BUS2_Q] = -3.0;
        setMultipliers(model, lambda);
        success      *= model.evaluateHessian(0.0) == 0;
        const auto h  = MapFromCsr(model.getCsrHessian());
        success      *= h[IR].at(VR2) == 2.0 && h[IR].at(VI2) == -3.0;
        success      *= h[II].at(VR2) == 3.0 && h[II].at(VI2) == 2.0;
        return success.report(__func__);
      }

      /// Central differences of the constraints and the Lagrangian gradient.
      TestOutcome steadyStateDerivatives()
      {
        auto       model   = system();
        TestStatus success = model.allocate() == 0 && model.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        setVariables(model, POINT);
        std::array<double, NUM_CONSTRAINTS> lambda;
        for (size_t i = 0; i < lambda.size(); ++i)
        {
          lambda[i] = std::cos(static_cast<double>(i));
        }
        setMultipliers(model, lambda);
        success       *= model.evaluateJacobian() == 0 && model.evaluateHessian(SIGMA) == 0;
        auto jacobian  = MapFromCsr(model.getCsrJacobian());
        auto hessian   = MapFromCsr(model.getCsrHessian());

        success *= isEqual(jacobian[MACHINE_DELTA].at(OMEGA), -2.0 * std::numbers::pi * FREQ_BASE);
        success *= isEqual(jacobian[MACHINE_IR].at(IR), VA_BASE / 200.0e6);
        success *= isEqual(jacobian[MACHINE_II].at(II), VA_BASE / 200.0e6);
        success *= isEqual(jacobian[GOVERNOR_PM].at(PM), -VA_BASE / 150.0e6);
        for (size_t col : {DELTA, OMEGA, TE, XTURB, PV, PM, PREF, EFD})
        {
          for (size_t row = 0; row < MACHINE_DELTA; ++row)
          {
            success *= !jacobian[row].contains(col);
          }
          success *= !hessian[col].contains(P) && !hessian[col].contains(Q);
        }
        for (size_t row = MACHINE_DELTA; row < jacobian.size(); ++row)
        {
          success *= !jacobian[row].contains(P) && !jacobian[row].contains(Q);
        }

        const auto evaluate = [&](const auto& point)
        {
          setVariables(model, point);
          success *= model.evaluateConstraints() == 0 && model.evaluateGradient() == 0 && model.evaluateJacobian() == 0;
          std::array<double, NUM_CONSTRAINTS> g;
          std::array<double, POINT.size()>    gradient;
          std::copy_n(model.g().getData(), g.size(), g.begin());
          for (size_t col = 0; col < gradient.size(); ++col)
          {
            gradient[col] = SIGMA * model.gradient().getData()[col];
          }
          const auto j = MapFromCsr(model.getCsrJacobian());
          for (size_t row = 0; row < j.size(); ++row)
          {
            for (const auto& [col, value] : j[row])
            {
              gradient[col] += lambda[row] * value;
            }
          }
          return std::pair{g, gradient};
        };

        constexpr double step = 1.0e-6;
        for (size_t col = 0; col < POINT.size(); ++col)
        {
          auto x                     = POINT;
          x[col]                    += step;
          const auto [above, plus]   = evaluate(x);
          x[col]                     = POINT[col] - step;
          const auto [below, minus]  = evaluate(x);
          for (size_t row = 0; row < above.size(); ++row)
          {
            success *= isEqual(jacobian[row][col], (above[row] - below[row]) / (2.0 * step), 1.0e-7);
          }
          for (size_t row = col; row < plus.size(); ++row)
          {
            success *= isEqual(hessian[row][col], (plus[row] - minus[row]) / (2.0 * step), 1.0e-7);
          }
        }
        return success.report(__func__);
      }

      /// On a lossless network P + Pm = Pload and pref = R Pm at rest.
      bool optimalDispatch(const SystemT& model) const
      {
        const auto*  x = model.x().getData();
        const double p = BETA * (LOAD_P - PM_TARGET) / (ALPHA + BETA);
        return isEqual(x[P], p, 1.0e-7) && isEqual(x[PM], LOAD_P - p, 1.0e-7)
               && isEqual(x[EFD], EFD_TARGET, 1.0e-7);
      }

      /// Reload the solved voltages and terminal currents in an independent
      /// PhasorDynamics system. The OPF generator becomes a second machine.
      bool atRest(const SystemT& model) const
      {
        DataT data;
        data.freq_base = FREQ_BASE;
        data.va_base   = VA_BASE;
        const auto* x  = model.x().getData();
        for (size_t i = 0; i < 2; ++i)
        {
          auto& bus          = data.bus.emplace_back();
          bus.bus_id         = i + 1;
          bus.bus_type       = DataT::BusDataT::BusType::DEFAULT;
          bus.initial_values = {{PD::BusInitialValues::Vr, x[2 * i]}, {PD::BusInitialValues::Vi, x[2 * i + 1]}};
        }
        auto& line                               = data.branch.emplace_back();
        line.buses                               = {{PD::BranchBuses::bus1, 1}, {PD::BranchBuses::bus2, 2}};
        line.parameters[PD::BranchParameters::X] = X;

        using Complex     = std::complex<double>;
        const auto supply = std::conj(Complex{x[P], x[Q]} / Complex{x[VR1], x[VI1]});
        const auto demand = std::conj(Complex{-LOAD_P, -LOAD_Q} / Complex{x[VR2], x[VI2]});

        auto& load                                     = data.loadzip.emplace_back();
        load.buses[PD::LoadZIPBuses::bus]              = 2;
        load.parameters[PD::LoadZIPParameters::alphaP] = 1.0;
        load.initial_values                            = {{PD::LoadZIPInitialValues::ir, demand.real()},
                                                          {PD::LoadZIPInitialValues::ii, demand.imag()}};

        using Value                                 = PD::GenClassicalInitialValues;
        auto& generator                             = data.genclassical.emplace_back();
        generator.buses[PD::GenClassicalBuses::bus] = 1;
        generator.initial_values                    = {{Value::ir, supply.real()}, {Value::ii, supply.imag()}};

        data.signal = {{"speed", 0}, {"pmech", 1}, {"pref", 2}, {"efd", 3}};

        auto& machine                                                = data.genclassical.emplace_back(machineData());
        machine.disambiguation_string                                = "machine";
        machine.buses[PD::GenClassicalBuses::bus]                    = 2;
        machine.initial_values                                       = {{Value::ir, x[IR]}, {Value::ii, x[II]}};
        machine.signal_outputs[PD::GenClassicalSignalOutputs::speed] = 0;
        machine.signal_inputs[PD::GenClassicalSignalInputs::pmech]   = 1;
        machine.signal_inputs[PD::GenClassicalSignalInputs::efd]     = 3;

        auto& governor                                                   = data.gov.emplace_back(governorData());
        governor.disambiguation_string                                   = "governor";
        governor.signal_inputs[PD::Governor::Tgov1SignalInputs::speed]   = 0;
        governor.signal_inputs[PD::Governor::Tgov1SignalInputs::pref]    = 2;
        governor.signal_outputs[PD::Governor::Tgov1SignalOutputs::pmech] = 1;

        // Initialization writes the field voltage and governor reference
        // to these signals from the terminal operating point.
        auto& inputs                                                     = data.constant_source.emplace_back();
        inputs.signal_outputs[PD::ConstantSignalSourceSignalOutputs::sr] = 2;
        inputs.signal_outputs[PD::ConstantSignalSourceSignalOutputs::si] = 3;

        PD::SystemModel<double, size_t> fresh(data);
        if (fresh.allocate() || fresh.initialize() || fresh.yp().setToZero() || fresh.evaluateResidual())
        {
          return false;
        }
        const auto* f    = fresh.getResidual().getData();
        const auto  same = [](double a, double b)
        { return std::abs(a - b) < 1.0e-6; };
        return std::all_of(f, f + fresh.size(), [](double value)
                           { return std::abs(value) < 1.0e-6; })
               && std::equal(x + DELTA, x + XTURB, fresh.getComponent(machine.label())->y().getData(), same)
               && std::equal(x + XTURB, x + PREF, fresh.getComponent(governor.label())->y().getData(), same)
               && same(x[PREF], fresh.getSignalNode(2)->read())
               && same(x[EFD], fresh.getSignalNode(3)->read());
      }
    };
  } // namespace Testing
} // namespace GridKit
