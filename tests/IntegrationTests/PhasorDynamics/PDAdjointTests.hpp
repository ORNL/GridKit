/**
 * @file PDAdjointTests.hpp
 * @brief Adjoint gradients and Hessians of controllers with closed-form step responses.
 */
#pragma once

#include <array>
#include <cmath>
#include <initializer_list>
#include <iostream>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include <GridKit/Model/PhasorDynamics/Exciter/SCRX/ScrxData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/Tgov1/Tgov1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Objective/SignalObjectiveData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalSource/ConstantSignalSourceData.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/IEEEST/IeeestData.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModel.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModelData.hpp>
#include <GridKit/Solver/Dynamic/AdjointSimulation.hpp>
#include <GridKit/Testing/Testing.hpp>

namespace GridKit
{
  namespace Testing
  {
    template <class ScalarT, typename IdxT>
    class PDAdjointTests
    {
    private:
      using RealT        = ScalarT;
      using SystemT      = PhasorDynamics::SystemModel<ScalarT, IdxT>;
      using SystemDataT  = PhasorDynamics::SystemModelData<RealT, IdxT>;
      using SourceParams = PhasorDynamics::ConstantSignalSourceParameters;
      using SourceOutput = PhasorDynamics::ConstantSignalSourceSignalOutputs;

      static constexpr RealT SOLVER_TOLERANCE = 1.0e-9;

      /// Largest measured difference from the closed forms: 3e-8
      static constexpr RealT GRADIENT_TOLERANCE = 1.0e-7;

    public:
      /**
       * @brief Integral of the TGOV1 mechanical power after steps of the
       * reference and the speed, without a limit.
       */
      TestOutcome tgov1Step()
      {
        using namespace PhasorDynamics::Governor;

        TestStatus success = true;

        constexpr RealT R    = 0.05;
        constexpr RealT T1   = 0.5;
        constexpr RealT T2   = 1.0;
        constexpr RealT T3   = 2.0;
        constexpr RealT Dt   = 0.5;
        constexpr RealT time = 4.0;

        constexpr RealT pref  = 0.03;
        constexpr RealT speed = 0.01;

        SystemDataT data;
        addSignal(data, 0);
        addSource(data, 1, "speed");
        addSource(data, 2, "pref");

        auto& governor                                     = data.gov.emplace_back();
        governor.device_class                              = "Tgov1";
        governor.disambiguation_string                     = "1";
        governor.signal_outputs[Tgov1SignalOutputs::pmech] = 0;
        governor.signal_inputs[Tgov1SignalInputs::speed]   = 1;
        governor.signal_inputs[Tgov1SignalInputs::pref]    = 2;
        governor.parameters[Tgov1Parameters::Trate]        = 100.0;
        governor.parameters[Tgov1Parameters::R]            = R;
        governor.parameters[Tgov1Parameters::T1]           = T1;
        governor.parameters[Tgov1Parameters::T2]           = T2;
        governor.parameters[Tgov1Parameters::T3]           = T3;
        governor.parameters[Tgov1Parameters::Pvmax]        = 10.0;
        governor.parameters[Tgov1Parameters::Pvmin]        = -10.0;
        governor.parameters[Tgov1Parameters::Dt]           = Dt;

        addObjective(data, 1.0, 0.0);

        AdjointSystem adjoint(data);
        adjoint.addStep("ConstantSignalSource_speed", SourceParams::Sr, speed);
        adjoint.addStep("ConstantSignalSource_pref", SourceParams::Sr, pref);
        adjoint.solve(time);

        const RealT gain     = (pref - speed) / R;
        const RealT integral = stepIntegral(T2, T1, T3, time);

        success *= matches("integral", adjoint.objective(), gain * integral - Dt * speed * time);
        success *= matches("pref", adjoint.gradient("ConstantSignalSource_pref", SourceParams::Sr), integral / R);
        success *= matches("speed", adjoint.gradient("ConstantSignalSource_speed", SourceParams::Sr), -integral / R - Dt * time);
        success *= matches("R", adjoint.gradient("Tgov1_1", Tgov1Parameters::R), -gain * integral / R);
        success *= matches("T1", adjoint.gradient("Tgov1_1", Tgov1Parameters::T1), gain * stepIntegralByLag(T2, T1, T3, time));
        success *= matches("T2", adjoint.gradient("Tgov1_1", Tgov1Parameters::T2), gain * stepIntegralByLead(T1, T3, time));
        success *= matches("T3", adjoint.gradient("Tgov1_1", Tgov1Parameters::T3), gain * stepIntegralByLag(T2, T3, T1, time));
        success *= matches("Dt", adjoint.gradient("Tgov1_1", Tgov1Parameters::Dt), -speed * time);

        return success.report(__func__);
      }

      /**
       * @brief Integral of the SCRX field voltage after a step of the voltage
       * reference, with and without the exciter lag.
       */
      TestOutcome scrxStep()
      {
        using namespace PhasorDynamics::Exciter;

        TestStatus success = true;

        constexpr RealT Ta   = 0.5;
        constexpr RealT Tb   = 1.5;
        constexpr RealT K    = 2.0;
        constexpr RealT time = 3.0;
        constexpr RealT vref = 0.05;

        for (const RealT Te : {0.25, 0.0})
        {
          SystemDataT data;
          addSignal(data, 0);
          addSource(data, 1, "ec");
          addSource(data, 2, "vref");

          auto& exciter                                  = data.scrx.emplace_back();
          exciter.device_class                           = "Scrx";
          exciter.disambiguation_string                  = "1";
          exciter.signal_outputs[ScrxSignalOutputs::efd] = 0;
          exciter.signal_inputs[ScrxSignalInputs::ec]    = 1;
          exciter.signal_inputs[ScrxSignalInputs::vref]  = 2;
          exciter.parameters[ScrxParameters::Ta]         = Ta;
          exciter.parameters[ScrxParameters::Tb]         = Tb;
          exciter.parameters[ScrxParameters::K]          = K;
          exciter.parameters[ScrxParameters::Te]         = Te;
          exciter.parameters[ScrxParameters::Cswitch]    = 1.0;

          addObjective(data, 1.0, 0.0);

          AdjointSystem adjoint(data);
          adjoint.addStep("ConstantSignalSource_vref", SourceParams::Sr, vref);
          adjoint.solve(time);

          const RealT gain     = K * vref;
          const RealT integral = stepIntegral(Ta, Tb, Te, time);

          success *= matches("integral", adjoint.objective(), gain * integral);
          success *= matches("vref", adjoint.gradient("ConstantSignalSource_vref", SourceParams::Sr), K * integral);
          success *= matches("ec", adjoint.gradient("ConstantSignalSource_ec", SourceParams::Sr), -K * integral);
          success *= matches("K", adjoint.gradient("Scrx_1", ScrxParameters::K), vref * integral);
          success *= matches("Ta", adjoint.gradient("Scrx_1", ScrxParameters::Ta), gain * stepIntegralByLead(Tb, Te, time));
          success *= matches("Tb", adjoint.gradient("Scrx_1", ScrxParameters::Tb), gain * stepIntegralByLag(Ta, Tb, Te, time));
          if (Te > ZERO<RealT>)
          {
            success *= matches("Te", adjoint.gradient("Scrx_1", ScrxParameters::Te), gain * stepIntegralByLag(Ta, Te, Tb, time));
          }
        }

        return success.report(__func__);
      }

      /**
       * @brief Hessian of the integral of the IEEEST output after a step of
       * its input, without a limit.
       */
      TestOutcome ieeestStep()
      {
        TestStatus success = true;

        constexpr RealT Ks    = 2.0;
        constexpr RealT T1    = 0.5;
        constexpr RealT T2    = 1.0;
        constexpr RealT T4    = 0.25;
        constexpr RealT time  = 2.0;
        constexpr RealT input = 0.05;

        SystemDataT data = stabilizerData(Ks, T1, T2, T4);
        addObjective(data, 1.0, 0.0);

        AdjointSystem adjoint(data);
        adjoint.addStep("ConstantSignalSource_input", SourceParams::Sr, input);
        adjoint.setSensitivityParameters("Ieeest_1", {IeeestParams::Ks, IeeestParams::T1, IeeestParams::T2});
        adjoint.solve(time);

        const RealT integral = stepIntegral(T1, T2, T4, time);
        const RealT by_lead  = stepIntegralByLead(T2, T4, time);
        const RealT by_lag   = stepIntegralByLag(T1, T2, T4, time);

        // Derivatives of by_lead and by_lag with respect to the lag
        const RealT lead_lag = (decayIntegralByLag(T2, time) - by_lead) / (T2 - T4);
        const RealT lag_lag  = ((T4 - T1) * lead_lag - decayIntegralByLag(T2, time)
                               - (T2 - T1) * decayIntegralByLagTwice(T2, time) - by_lag)
                              / (T2 - T4);

        success *= matches("integral", adjoint.objective(), input * Ks * integral);
        success *= matches("Ks", adjoint.gradient("Ieeest_1", IeeestParams::Ks), input * integral);
        success *= matches("T1", adjoint.gradient("Ieeest_1", IeeestParams::T1), input * Ks * by_lead);
        success *= matches("T2", adjoint.gradient("Ieeest_1", IeeestParams::T2), input * Ks * by_lag);
        success *= matches("Ks Ks", adjoint.hessian(0), ZERO<RealT>);
        success *= matches("T1 Ks", adjoint.hessian(1), input * by_lead);
        success *= matches("T1 T1", adjoint.hessian(2), ZERO<RealT>);
        success *= matches("T2 Ks", adjoint.hessian(3), input * by_lag);
        success *= matches("T2 T1", adjoint.hessian(4), input * Ks * lead_lag);
        success *= matches("T2 T2", adjoint.hessian(5), input * Ks * lag_lag);

        return success.report(__func__);
      }

      /**
       * @brief Hessian of a quadratic objective in the IEEEST output after a
       * step of its input, with one lag and without a limit.
       */
      TestOutcome ieeestQuadraticObjective()
      {
        TestStatus success = true;

        constexpr RealT Ks    = 2.0;
        constexpr RealT T2    = 1.0;
        constexpr RealT time  = 2.0;
        constexpr RealT input = 0.05;

        constexpr RealT Kl  = 0.5;
        constexpr RealT Kq  = 2.0;
        constexpr RealT ref = 0.02;

        SystemDataT data = stabilizerData(Ks, 0.0, T2, 0.0);
        addObjective(data, Kl, Kq, ref);

        AdjointSystem adjoint(data);
        adjoint.addStep("ConstantSignalSource_input", SourceParams::Sr, input);
        adjoint.setSensitivityParameters("Ieeest_1", {IeeestParams::Ks, IeeestParams::T2});
        adjoint.solve(time);

        // Integral of the unit step response and its derivatives with respect to T2
        const RealT response         = time - decayIntegral(T2, time);
        const RealT response_by_lag  = -decayIntegralByLag(T2, time);
        const RealT response_lag_lag = -decayIntegralByLagTwice(T2, time);

        // Integral of the squared unit step response and its derivatives with respect to T2
        const RealT square         = time - 2.0 * decayIntegral(T2, time) + 0.5 * decayIntegral(T2, 2.0 * time);
        const RealT square_by_lag  = -2.0 * decayIntegralByLag(T2, time) + 0.5 * decayIntegralByLag(T2, 2.0 * time);
        const RealT square_lag_lag = -2.0 * decayIntegralByLagTwice(T2, time) + 0.5 * decayIntegralByLagTwice(T2, 2.0 * time);

        // The integrand is linear * response + quadratic * response^2 + constant
        const RealT linear    = (Kl - 2.0 * Kq * ref) * input * Ks;
        const RealT quadratic = Kq * input * input * Ks * Ks;
        const RealT constant  = (Kq * ref - Kl) * ref;

        success *= matches("integral", adjoint.objective(), linear * response + quadratic * square + constant * time);
        success *= matches("Ks", adjoint.gradient("Ieeest_1", IeeestParams::Ks), (linear * response + 2.0 * quadratic * square) / Ks);
        success *= matches("T2", adjoint.gradient("Ieeest_1", IeeestParams::T2), linear * response_by_lag + quadratic * square_by_lag);
        success *= matches("Kl", adjoint.gradient("SignalObjective_1", ObjectiveParams::Kl), input * Ks * response - ref * time);
        success *= matches("Kq",
                           adjoint.gradient("SignalObjective_1", ObjectiveParams::Kq),
                           input * input * Ks * Ks * square - 2.0 * ref * input * Ks * response + ref * ref * time);
        success *= matches("ref",
                           adjoint.gradient("SignalObjective_1", ObjectiveParams::ref),
                           -2.0 * Kq * input * Ks * response + (2.0 * Kq * ref - Kl) * time);
        success *= matches("Ks Ks", adjoint.hessian(0), 2.0 * quadratic * square / (Ks * Ks));
        success *= matches("T2 Ks", adjoint.hessian(1), (linear * response_by_lag + 2.0 * quadratic * square_by_lag) / Ks);
        success *= matches("T2 T2", adjoint.hessian(2), linear * response_lag_lag + quadratic * square_lag_lag);

        return success.report(__func__);
      }

    private:
      using IeeestParams    = PhasorDynamics::Stabilizer::IeeestParameters;
      using ObjectiveParams = PhasorDynamics::SignalObjectiveParameters;

      /// System simulated in two intervals of the same length
      class AdjointSystem
      {
      public:
        explicit AdjointSystem(const SystemDataT& data)
        {
          for (auto& system : systems_)
          {
            system = std::make_unique<SystemT>(data);
            system->allocate();
          }
        }

        /// Step a parameter from its value in the data, which gives the initial state
        template <typename Parameter>
        void addStep(const std::string& label, Parameter parameter, RealT value)
        {
          steps_.emplace_back(index(label, parameter), value);
        }

        template <typename Parameter>
        void setSensitivityParameters(const std::string& label, std::initializer_list<Parameter> parameters)
        {
          std::vector<IdxT> indices;
          for (const auto parameter : parameters)
          {
            indices.push_back(index(label, parameter));
          }
          for (auto& system : systems_)
          {
            system->setSensitivityParameters(indices);
          }
        }

        void solve(RealT time)
        {
          simulation_.addInterval(*systems_[0], HALF<RealT> * time);
          simulation_.addInterval(*systems_[1], time);
          for (auto& system : systems_)
          {
            for (const auto& [position, value] : steps_)
            {
              system->param().getData()[position] = value;
            }
            system->applyParameters();
          }
          simulation_.evaluateDerivatives();
        }

        RealT objective() const
        {
          return simulation_.objective();
        }

        template <typename Parameter>
        RealT gradient(const std::string& label, Parameter parameter) const
        {
          return simulation_.gradient()[index(label, parameter)];
        }

        /// Entry of the lower triangle, row by row
        RealT hessian(size_t i) const
        {
          return simulation_.hessian()[i];
        }

      private:
        template <typename Parameter>
        IdxT index(const std::string& label, Parameter parameter) const
        {
          return systems_[0]->getComponent(label)->getParameterOffset() + static_cast<IdxT>(parameter);
        }

        std::array<std::unique_ptr<SystemT>, 2>                     systems_;
        std::vector<std::pair<IdxT, RealT>>                         steps_;
        AnalysisManager::Sundials::AdjointSimulation<ScalarT, IdxT> simulation_{ZERO<RealT>, SOLVER_TOLERANCE, SOLVER_TOLERANCE, 0};
      };

      /// Ks (1 + T1 s) / ((1 + T2 s) (1 + T4 s)) from the source "input" to signal 0
      static SystemDataT stabilizerData(RealT Ks, RealT T1, RealT T2, RealT T4)
      {
        using namespace PhasorDynamics::Stabilizer;

        SystemDataT data;
        addSignal(data, 0);
        addSource(data, 1, "input");

        auto& stabilizer                                       = data.stabilizer.emplace_back();
        stabilizer.device_class                                = "Ieeest";
        stabilizer.disambiguation_string                       = "1";
        stabilizer.signal_outputs[IeeestSignalOutputs::output] = 0;
        stabilizer.signal_inputs[IeeestSignalInputs::input]    = 1;
        stabilizer.parameters[IeeestParams::T1]                = T1;
        stabilizer.parameters[IeeestParams::T2]                = T2;
        stabilizer.parameters[IeeestParams::T3]                = 0.0;
        stabilizer.parameters[IeeestParams::T4]                = T4;
        stabilizer.parameters[IeeestParams::T5]                = 0.0;
        stabilizer.parameters[IeeestParams::T6]                = 0.0;
        stabilizer.parameters[IeeestParams::Ks]                = Ks;
        stabilizer.parameters[IeeestParams::Lsmin]             = -10.0;
        stabilizer.parameters[IeeestParams::Lsmax]             = 10.0;
        return data;
      }

      /// Integrate Kl (u - ref) + Kq (u - ref)^2 for the signal 0
      static void addObjective(SystemDataT& data, RealT Kl, RealT Kq, RealT ref = 0.0)
      {
        auto& objective                                                             = data.signal_objective.emplace_back();
        objective.device_class                                                      = "SignalObjective";
        objective.disambiguation_string                                             = "1";
        objective.signal_inputs[PhasorDynamics::SignalObjectiveSignalInputs::input] = 0;
        objective.parameters[ObjectiveParams::Kl]                                   = Kl;
        objective.parameters[ObjectiveParams::Kq]                                   = Kq;
        objective.parameters[ObjectiveParams::ref]                                  = ref;
      }

      static void addSignal(SystemDataT& data, IdxT signal_id)
      {
        auto& signal     = data.signal.emplace_back();
        signal.signal_id = signal_id;
      }

      static void addSource(SystemDataT& data, IdxT signal_id, const std::string& name)
      {
        addSignal(data, signal_id);
        auto& source                            = data.constant_source.emplace_back();
        source.device_class                     = "ConstantSignalSource";
        source.disambiguation_string            = name;
        source.signal_outputs[SourceOutput::sr] = signal_id;
      }

      /// Time integral of the decay of a lag, zero for a zero time constant
      static RealT decayIntegral(RealT lag, RealT time)
      {
        return lag * (ONE<RealT> - std::exp(-time / lag));
      }

      /// Derivative of decayIntegral() with respect to `lag`
      static RealT decayIntegralByLag(RealT lag, RealT time)
      {
        return ONE<RealT> - (ONE<RealT> + time / lag) * std::exp(-time / lag);
      }

      /// Second derivative of decayIntegral() with respect to `lag`
      static RealT decayIntegralByLagTwice(RealT lag, RealT time)
      {
        return -time * time / (lag * lag * lag) * std::exp(-time / lag);
      }

      /// Time integral of the unit step response of (1 + lead s) / ((1 + lag s) (1 + other_lag s))
      static RealT stepIntegral(RealT lead, RealT lag, RealT other_lag, RealT time)
      {
        return time
               - ((lag - lead) * decayIntegral(lag, time) - (other_lag - lead) * decayIntegral(other_lag, time))
                     / (lag - other_lag);
      }

      /// Derivative of stepIntegral() with respect to `lead`
      static RealT stepIntegralByLead(RealT lag, RealT other_lag, RealT time)
      {
        return (decayIntegral(lag, time) - decayIntegral(other_lag, time)) / (lag - other_lag);
      }

      /// Derivative of stepIntegral() with respect to `lag`
      static RealT stepIntegralByLag(RealT lead, RealT lag, RealT other_lag, RealT time)
      {
        return ((other_lag - lead) * stepIntegralByLead(lag, other_lag, time)
                - (lag - lead) * decayIntegralByLag(lag, time))
               / (lag - other_lag);
      }

      static bool matches(const char* name, RealT value, RealT expected)
      {
        const bool equal = isEqual(value, expected, GRADIENT_TOLERANCE);
        if (!equal)
        {
          std::cout << name << ": " << value << " != " << expected << "\n";
        }
        return equal;
      }
    };
  } // namespace Testing
} // namespace GridKit
