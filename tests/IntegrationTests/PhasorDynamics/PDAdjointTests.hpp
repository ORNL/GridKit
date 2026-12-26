/**
 * @file PDAdjointTests.hpp
 * @brief Adjoint gradients of controllers with closed-form step responses.
 */
#pragma once

#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include <GridKit/Model/PhasorDynamics/Exciter/SCRX/ScrxData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/Tgov1/Tgov1Data.hpp>
#include <GridKit/Model/PhasorDynamics/SignalSource/ConstantSignalSourceData.hpp>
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

    private:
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
        const RealT decay_by_lag = ONE<RealT> - (ONE<RealT> + time / lag) * std::exp(-time / lag);

        return ((other_lag - lead) * stepIntegralByLead(lag, other_lag, time) - (lag - lead) * decay_by_lag)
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
