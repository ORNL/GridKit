/**
 * @file PDAdjointTests.hpp
 * @brief Adjoint gradients and Hessians of controllers with closed-form step responses.
 */
#pragma once

#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include <GridKit/Model/PhasorDynamics/Exciter/SCRX/ScrxData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/Tgov1/Tgov1Data.hpp>
#include <GridKit/Model/PhasorDynamics/SignalSource/ConstantSignalSourceData.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/IEEEST/IeeestData.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModel.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModelData.hpp>
#include <GridKit/Solver/Dynamic/Ida.hpp>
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

        AdjointSystem adjoint(data, 0);
        adjoint.parameter("ConstantSignalSource_speed", SourceParams::Sr) = speed;
        adjoint.parameter("ConstantSignalSource_pref", SourceParams::Sr)  = pref;
        adjoint.solve(time);

        const RealT gain     = (pref - speed) / R;
        const RealT integral = stepIntegral(T2, T1, T3, time);

        success *= matches("integral", adjoint.objective, gain * integral - Dt * speed * time);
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

          AdjointSystem adjoint(data, 0);
          adjoint.parameter("ConstantSignalSource_vref", SourceParams::Sr) = vref;
          adjoint.solve(time);

          const RealT gain     = K * vref;
          const RealT integral = stepIntegral(Ta, Tb, Te, time);

          success *= matches("integral", adjoint.objective, gain * integral);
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

        HessianSystem adjoint(stabilizerData(Ks, T1, T2, T4), false, {IeeestParams::Ks, IeeestParams::T1, IeeestParams::T2});
        adjoint.solve(input, time);

        const RealT integral = stepIntegral(T1, T2, T4, time);
        const RealT by_lead  = stepIntegralByLead(T2, T4, time);
        const RealT by_lag   = stepIntegralByLag(T1, T2, T4, time);

        // Derivatives of by_lead and by_lag with respect to the lag
        const RealT lead_lag = (decayIntegralByLag(T2, time) - by_lead) / (T2 - T4);
        const RealT lag_lag  = ((T4 - T1) * lead_lag - decayIntegralByLag(T2, time)
                               - (T2 - T1) * decayIntegralByLagTwice(T2, time) - by_lag)
                              / (T2 - T4);

        success *= matches("integral", adjoint.objective, input * Ks * integral);
        success *= matches("Ks", adjoint.gradient[0], input * integral);
        success *= matches("T1", adjoint.gradient[1], input * Ks * by_lead);
        success *= matches("T2", adjoint.gradient[2], input * Ks * by_lag);
        success *= matches("Ks Ks", adjoint.hessian[0], ZERO<RealT>);
        success *= matches("T1 Ks", adjoint.hessian[1], input * by_lead);
        success *= matches("T1 T1", adjoint.hessian[2], ZERO<RealT>);
        success *= matches("T2 Ks", adjoint.hessian[3], input * by_lag);
        success *= matches("T2 T1", adjoint.hessian[4], input * Ks * lead_lag);
        success *= matches("T2 T2", adjoint.hessian[5], input * Ks * lag_lag);

        return success.report(__func__);
      }

      /**
       * @brief Hessian of the integral of the squared IEEEST output after a
       * step of its input, with one lag and without a limit.
       */
      TestOutcome ieeestSquaredStep()
      {
        TestStatus success = true;

        constexpr RealT Ks    = 2.0;
        constexpr RealT T2    = 1.0;
        constexpr RealT time  = 2.0;
        constexpr RealT input = 0.05;

        HessianSystem adjoint(stabilizerData(Ks, 0.0, T2, 0.0), true, {IeeestParams::Ks, IeeestParams::T2});
        adjoint.solve(input, time);

        // Integral of (1 - exp(-t / T2))^2 and its derivatives with respect to T2
        const RealT integral = time - 2.0 * decayIntegral(T2, time) + 0.5 * decayIntegral(T2, 2.0 * time);
        const RealT by_lag   = -2.0 * decayIntegralByLag(T2, time) + 0.5 * decayIntegralByLag(T2, 2.0 * time);
        const RealT lag_lag  = -2.0 * decayIntegralByLagTwice(T2, time) + 0.5 * decayIntegralByLagTwice(T2, 2.0 * time);

        const RealT input_squared  = input * input;
        success                   *= matches("integral", adjoint.objective, input_squared * Ks * Ks * integral);
        success                   *= matches("Ks", adjoint.gradient[0], 2.0 * input_squared * Ks * integral);
        success                   *= matches("T2", adjoint.gradient[1], input_squared * Ks * Ks * by_lag);
        success                   *= matches("Ks Ks", adjoint.hessian[0], 2.0 * input_squared * integral);
        success                   *= matches("T2 Ks", adjoint.hessian[1], 2.0 * input_squared * Ks * by_lag);
        success                   *= matches("T2 T2", adjoint.hessian[2], input_squared * Ks * Ks * lag_lag);

        return success.report(__func__);
      }

    private:
      using IeeestParams = PhasorDynamics::Stabilizer::IeeestParameters;

      /// System with the time integral of one signal as its objective
      class AdjointSystem
      {
      public:
        AdjointSystem(const SystemDataT& data, IdxT signal_id)
          : system_(data),
            ida_(&system_)
        {
          system_.allocate();
          system_.setObjective(signal_id);
          ida_.setTolerance(SOLVER_TOLERANCE, SOLVER_TOLERANCE);
          ida_.setQuadratureTolerance(SOLVER_TOLERANCE, SOLVER_TOLERANCE);
          ida_.setBackwardTolerance(SOLVER_TOLERANCE, SOLVER_TOLERANCE);
          ida_.setBackwardQuadratureTolerance(SOLVER_TOLERANCE, SOLVER_TOLERANCE);
          ida_.configureSimulation();
          ida_.configureAdjoint();
          ida_.configureQuadrature();
        }

        template <typename Parameter>
        ScalarT& parameter(const std::string& label, Parameter parameter)
        {
          return system_.param().getData()[index(label, parameter)];
        }

        /// Integrate the objective forward and its gradient backward
        void solve(RealT time)
        {
          system_.applyParameters();
          ida_.initializeAdjoint();
          ida_.initializeSimulation(ZERO<RealT>);
          ida_.initializeQuadrature();
          ida_.runForwardSimulation(time);
          objective = ida_.getIntegral()[0];
          ida_.initializeBackwardSimulation(time);
          ida_.runBackwardSimulation(ZERO<RealT>);
        }

        template <typename Parameter>
        RealT gradient(const std::string& label, Parameter parameter)
        {
          return -ida_.getAdjointIntegral()[index(label, parameter)];
        }

        RealT objective{0.0};

      private:
        template <typename Parameter>
        size_t index(const std::string& label, Parameter parameter)
        {
          return system_.getComponent(label)->getParameterOffset() + static_cast<size_t>(parameter);
        }

        SystemT                                       system_;
        AnalysisManager::Sundials::Ida<ScalarT, IdxT> ida_;
      };

      /// IEEEST with exact second derivatives, simulated in two intervals of the same length
      class HessianSystem
      {
      public:
        HessianSystem(const SystemDataT& data, bool squared, const std::vector<IeeestParams>& parameters)
          : gradient(parameters.size()),
            hessian(parameters.size() * (parameters.size() + 1) / 2),
            first_(data, squared, parameters),
            second_(data, squared, parameters)
        {
        }

        void solve(RealT input, RealT time)
        {
          const RealT middle = 0.5 * time;

          first_.start(input);
          first_.ida.getDefaultInitialCondition();
          first_.forward(ZERO<RealT>, middle);
          second_.start(input);
          second_.ida.setInitialCondition(first_.ida);
          second_.forward(middle, time);

          second_.ida.initializeBackwardSimulation(time);
          second_.ida.runBackwardSimulation(middle);
          first_.system.yB().copyFromExternal(second_.system.yB());
          first_.system.ypB().copyFromExternal(second_.system.ypB());
          first_.system.initializeSensitivity();
          first_.ida.initializeBackwardSimulation(middle, false);
          first_.ida.runBackwardSimulation(ZERO<RealT>);

          for (auto* interval : {&first_, &second_})
          {
            const RealT* integral  = interval->ida.getAdjointIntegral();
            objective             += interval->ida.getIntegral()[0];
            for (size_t i = 0; i < gradient.size(); ++i)
            {
              gradient[i] -= integral[interval->positions[i]];
            }
            for (size_t i = 0; i < hessian.size(); ++i)
            {
              hessian[i] -= integral[interval->system.sizeParams() + i];
            }
          }
        }

        RealT              objective{0.0};
        std::vector<RealT> gradient;
        std::vector<RealT> hessian; ///< Lower triangle, row by row

      private:
        struct Interval
        {
          Interval(const SystemDataT& data, bool squared, const std::vector<IeeestParams>& parameters)
            : system(data),
              ida(&system)
          {
            system.allocate();
            if (squared)
            {
              system.setSquaredObjective({0});
            }
            else
            {
              system.setObjective(0);
            }
            for (const auto parameter : parameters)
            {
              positions.push_back(system.getComponent("Ieeest_1")->getParameterOffset() + static_cast<IdxT>(parameter));
            }
            system.setSensitivityParameters(positions);

            ida.setTolerance(SOLVER_TOLERANCE, SOLVER_TOLERANCE);
            ida.setQuadratureTolerance(SOLVER_TOLERANCE, SOLVER_TOLERANCE);
            ida.setBackwardTolerance(SOLVER_TOLERANCE, SOLVER_TOLERANCE);
            ida.setBackwardQuadratureTolerance(SOLVER_TOLERANCE, SOLVER_TOLERANCE);
            ida.configureSimulation();
            ida.configureSensitivity();
            ida.configureAdjoint();
            ida.configureQuadrature();
          }

          void start(RealT input)
          {
            auto* source = system.getComponent("ConstantSignalSource_input");

            system.param().getData()[source->getParameterOffset() + static_cast<IdxT>(SourceParams::Sr)] = input;
            system.applyParameters();
          }

          void forward(RealT t0, RealT tf)
          {
            static constexpr IdxT MAX_STEPS = 500;

            ida.initializeAdjoint(MAX_STEPS);
            ida.initializeSimulation(t0);
            ida.initializeQuadrature();
            ida.runForwardSimulation(tf);
          }

          SystemT                                       system;
          AnalysisManager::Sundials::Ida<ScalarT, IdxT> ida;
          std::vector<IdxT>                             positions;
        };

        Interval first_;
        Interval second_;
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
