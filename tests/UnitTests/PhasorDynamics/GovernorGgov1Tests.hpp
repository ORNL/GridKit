#pragma once

#include <array>
#include <cmath>
#include <vector>

#include <GridKit/Definitions.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/GGOV1/Ggov1.hpp>
#include <GridKit/Testing/Testing.hpp>
#include <GridKit/Utilities/MapFromCsr.hpp>

namespace GridKit::Testing
{
  class GovernorGgov1Tests
  {
    using Data  = PhasorDynamics::Governor::Ggov1Data<double, size_t>;
    using P     = PhasorDynamics::Governor::Ggov1Parameters;
    using In    = PhasorDynamics::Governor::Ggov1SignalInputs;
    using State = PhasorDynamics::Governor::Ggov1InternalVariables;

    template <class ScalarT = double>
    struct Fixture
    {
      explicit Fixture(const Data& data, bool gas_connected = false)
        : model(data)
      {
        model.setSystemBase(60, 100e6);
        model.getPorts().out[PhasorDynamics::Governor::Ggov1SignalOutputs::pmech].connect(&output);
        if (gas_connected)
        {
          model.getPorts().out[PhasorDynamics::Governor::Ggov1SignalOutputs::m_inj].connect(&injection);
        }
        for (auto input : Utilities::enum_values<In>())
        {
          const auto i = static_cast<size_t>(input);
          indices[i]   = model.size() + i;
          nodes[i].link(&signals[i], &indices[i]);
          if (input != In::m_gas || gas_connected)
          {
            model.getPorts().in[input].connect(&nodes[i]);
          }
        }
        model.allocate();
        model.setSignalIndices();
        signal(In::pelec)  = 0.8;
        signal(In::pmwset) = 0.8;
        signal(In::ldref)  = 1.5;
        output.init(ScalarT{0.8});
      }

      ScalarT& signal(In input)
      {
        return signals[static_cast<size_t>(input)];
      }

      ScalarT& state(State variable)
      {
        return model.y().getData()[static_cast<size_t>(variable)];
      }

      ScalarT residual(State variable)
      {
        return model.getResidual().getData()[static_cast<size_t>(variable)];
      }

      PhasorDynamics::Governor::Ggov1<ScalarT, size_t>                                    model;
      PhasorDynamics::SignalNode<ScalarT, size_t>                                         output;
      PhasorDynamics::SignalNode<ScalarT, size_t>                                         injection;
      std::array<PhasorDynamics::SignalNode<ScalarT, size_t>, Utilities::enum_size<In>()> nodes{};
      std::array<ScalarT, Utilities::enum_size<In>()>                                     signals{};
      std::array<size_t, Utilities::enum_size<In>()>                                      indices{};
    };

    static Data turbine()
    {
      Data data;
      data.parameters = {
          {P::Trate, 200.0},
          {P::Wfnl, 0.1},
          {P::Kturb, 2.0},
          {P::Dm, 0.4},
          {P::Tpelec, 0.1},
          {P::Kdgov, 0.05},
          {P::Tdgov, 0.1},
          {P::Kpload, 2.0},
          {P::Kiload, 0.4},
          {P::Tfload, 0.2},
          {P::Tsa, 0.1},
          {P::Tsb, 0.5},
          {P::Tb, 0.5},
          {P::Tc, 0.2},
          {P::Ka, 10.0},
          {P::Ta, 0.2},
          {P::Aset, 0.01},
          {P::Ttrack, 0.02},
          {P::Kimw, 0.5},
          {P::Teng, 25.0},
      };
      return data;
    }

    static Data gasTurbine()
    {
      Data data              = turbine();
      data.parameters[P::Km] = 0.5;
      return data;
    }

  public:
    TestOutcome operatingPointAndControls()
    {
      TestStatus success = true;
      for (int selector : {-2, -1, 0, 1})
      {
        Data data                   = turbine();
        data.parameters[P::Rselect] = static_cast<double>(selector);
        Fixture f(data);
        if (f.model.initialize() != 0)
        {
          return TestStatus(false).report(__func__);
        }
        f.model.evaluateResidual();
        for (size_t row = 0; row < f.model.size(); ++row)
        {
          success *= std::abs(f.model.getResidual().getData()[row]) < 1e-10;
        }
        success             *= std::abs(f.state(State::XACT) - 0.3) < 1e-12;
        success             *= f.output.read() == 0.8;
        // At the initial fuel flow, a positive speed transient reduces the acceleration request.
        f.signal(In::speed)  = 0.02;
        f.model.evaluateResidual();
        success             *= f.residual(State::FSR) < -0.01;
        f.state(State::FSR) += f.residual(State::FSR);
        f.model.evaluateResidual();
        success *= f.residual(State::XTRACK) < -0.01;
        success *= f.residual(State::XACT) < 0;
        success *= std::abs(f.residual(State::PMECH) - (0.4 * 2 * 0.3 - 0.4) * 0.02) < 1e-12;
      }

      // A lower supervisory load reference takes control of the fuel selector.
      Fixture derated(turbine());
      if (derated.model.initialize() != 0)
      {
        return TestStatus(false).report(__func__);
      }
      derated.signal(In::ldref) = 0.4;
      derated.model.evaluateResidual();
      success                   *= derated.residual(State::FSR) < -0.1;
      derated.state(State::FSR) += derated.residual(State::FSR);
      derated.model.evaluateResidual();
      success *= derated.residual(State::XACT) < -0.9;
      success *= std::abs(derated.residual(State::PMECH)) < 1e-12;

      Data data;
      data.parameters = {{P::Rselect, size_t{0}}, {P::Flag, false}, {P::Dm, -2.0}, {P::Kpgov, 0.0}};
      Fixture f(data);
      if (f.model.initialize() != 0)
      {
        return TestStatus(false).report(__func__);
      }
      f.model.tagDifferentiable();
      success             *= !f.model.tag()[static_cast<size_t>(State::XTRACK)];
      success             *= !f.model.tag()[static_cast<size_t>(State::XTURB)];
      f.signal(In::speed)  = 0.1;
      f.model.evaluateResidual();
      success *= std::abs(f.residual(State::XTEMP) - 0.8 * (1 / (1.1 * 1.1) - 1)) < 1e-12;
      success *= std::abs(f.residual(State::PMECH)) < 1e-12;
      success *= f.residual(State::XI) < 0;

      // A pure load integrator starts with zero load error and integrates a derating request.
      data.parameters[P::Kiload] = 0.4;
      Fixture integral(data);
      integral.signal(In::ldref) = 0.8;
      if (integral.model.initialize() != 0)
      {
        return TestStatus(false).report(__func__);
      }
      integral.signal(In::ldref) = 0.6;
      integral.model.evaluateResidual();
      success *= std::abs(integral.residual(State::XLDINT) + 0.08) < 1e-12;

      return success.report(__func__);
    }

    TestOutcome gasCoupling()
    {
      TestStatus success = true;

      // Without a delivered flow the valve stroke sets the fuel flow.
      Fixture standard(gasTurbine());
      success *= standard.model.initialize() == 0;
      success *= standard.model.initialFuelMatches();
      success *= std::abs(standard.state(State::XACT) - 0.3) < 1e-12;
      success *= std::abs(standard.state(State::M_INJ) + 0.5 * 0.3) < 1e-12;

      // Injection supplies the delivered flow at the operating point.
      Fixture f(gasTurbine(), true);
      f.signal(In::m_gas)  = -0.5 * 0.3;
      success             *= f.model.initialize() == 0;
      success             *= f.model.initialFuelMatches();
      success             *= std::abs(f.signal(In::m_gas) + 0.5 * 0.3) < 1e-12;
      success             *= std::abs(f.injection.read() + 0.5 * 0.3) < 1e-12;
      success             *= std::abs(f.state(State::XACT) - 0.3) < 1e-12;
      f.model.evaluateResidual();
      for (size_t row = 0; row < f.model.size(); ++row)
      {
        success *= std::abs(f.model.getResidual().getData()[row]) < 1e-10;
      }

      // Half the delivered flow halves the fuel flow and leaves the request.
      f.signal(In::m_gas)  = -0.5 * 0.15;
      success             *= !f.model.initialFuelMatches();
      f.model.evaluateResidual();
      success *= std::abs(f.residual(State::M_INJ)) < 1e-12;
      success *= std::abs(f.residual(State::XTURB) - 2.0 * (0.15 - 0.3)) < 1e-12;

      // The delivered flow requires the request output.
      Fixture unrequested(gasTurbine());
      unrequested.model.getPorts().in[In::m_gas].connect(&unrequested.nodes[static_cast<size_t>(In::m_gas)]);
      success *= !unrequested.model.verify().passed();

      return success.report(__func__);
    }

#ifdef GRIDKIT_ENABLE_ENZYME
    TestOutcome jacobian()
    {
      Fixture<double>  f(gasTurbine(), true);
      TestStatus       success = f.model.initialize() == 0;
      constexpr double alpha   = 3.0;
      constexpr double step    = 1e-7;
      f.signal(In::speed)      = 0.001;
      f.signal(In::m_gas)      = -0.1;
      f.model.updateTime(0, alpha);
      f.model.evaluateResidual();
      f.model.evaluateJacobian();
      f.model.constructCsr();
      const auto                            jac = MapFromCsr(f.model.getCsrJacobian());
      Fixture<DependencyTracking::Variable> tracking(gasTurbine(), true);
      success                    *= tracking.model.initialize() == 0;
      tracking.signal(In::speed)  = f.signal(In::speed);
      tracking.signal(In::m_gas)  = f.signal(In::m_gas);
      for (size_t i = 0; i < tracking.signals.size(); ++i)
      {
        tracking.signals[i].setVariableNumber(2 * tracking.indices[i]);
      }
      tracking.model.updateTime(0, alpha);
      tracking.model.evaluateResidual();
      tracking.model.evaluateJacobian();
      const auto   tracked = MapFromCsr(tracking.model.getCsrJacobian());
      const size_t n       = f.model.size();
      for (size_t col = 0; col < n + f.signals.size(); ++col)
      {
        double&      value    = col < n ? f.model.y().getData()[col] : f.signals[col - n];
        const double original = value;
        const auto   sample   = [&](double h)
        {
          value = original + h;
          if (col < n)
          {
            f.model.yp().getData()[col] = alpha * h;
          }
          f.model.evaluateResidual();
          const auto* residual = f.model.getResidual().getData();
          return std::vector<double>(residual, residual + n);
        };
        const auto plus  = sample(step);
        const auto minus = sample(-step);
        value            = original;
        if (col < n)
        {
          f.model.yp().getData()[col] = 0;
        }
        for (size_t row = 0; row < n; ++row)
        {
          const auto   entry       = jac[row].find(col);
          const double ad          = entry == jac[row].end() ? 0 : entry->second;
          const double difference  = (plus[row] - minus[row]) / (2 * step);
          const auto   dep         = tracked[row].find(col);
          const double expected    = dep == tracked[row].end() ? 0 : dep->second;
          success                 *= std::abs(ad - expected) < 1e-10 * (1 + std::abs(ad));
          success                 *= std::abs(ad - difference) < 1e-6 * (1 + std::abs(ad));
        }
      }
      return success.report(__func__);
    }
#endif
  };
} // namespace GridKit::Testing
