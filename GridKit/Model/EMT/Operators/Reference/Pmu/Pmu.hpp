/**
 * @file Pmu.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT phasor measurement unit.
 */

#pragma once

#include <array>
#include <cstddef>
#include <string_view>

#include <GridKit/Model/EMT/Bus/Bus.hpp>
#include <GridKit/Model/EMT/Component.hpp>
#include <GridKit/Model/EMT/Operators/Reference/Pll/PllEquations.hpp>
#include <GridKit/Model/EMT/Operators/Reference/Pmu/PmuData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Internal variables of a `Pmu`, each of size 1
    enum class PmuInternalVariables : size_t
    {
      vms,   ///< Mean-square voltage [V^2]
      p,     ///< Active power [W]
      q,     ///< Reactive power [var]
      theta, ///< Angle [rad]
      x,     ///< Integrator state [rad/s]
      vrms,  ///< Line-to-line RMS voltage [V]
      omega, ///< Frequency [rad/s]
    };

    /// Phasor measurement unit on a three-phase bus
    template <typename scalar_type, typename index_type>
    class Pmu final : public Component<scalar_type, index_type>
    {
      using ComponentT = Component<scalar_type, index_type>;
      using IdxT       = index_type;
      using RealT      = typename ComponentT::RealT;

    public:
      using ModelDataT            = PmuData<RealT, IdxT>;
      using InternalVariablesT    = PmuInternalVariables;
      using BusesT                = PmuBuses;
      using SignalInputsT         = PmuSignalInputs;
      using SignalOutputsT        = PmuSignalOutputs;
      using MonitorableVariablesT = PmuMonitorableVariables;

      static constexpr const auto&      MANIFEST   = PMU_MANIFEST;
      static constexpr std::string_view CLASS_NAME = MANIFEST.class_name;
      static constexpr std::array       SIGNAL_OUTPUTS{InternalVariablesT::vrms,
                                                 InternalVariablesT::theta,
                                                 InternalVariablesT::omega,
                                                 InternalVariablesT::p,
                                                 InternalVariablesT::q};

      static constexpr std::array<IdxT, Utilities::enum_size<InternalVariablesT>()> NUM_INTERNAL_VARIABLES{1, 1, 1, 1, 1, 1, 1};
      static constexpr std::array<IdxT, Utilities::enum_size<BusesT>()>             NUM_BUS_VARIABLES{3};
      static constexpr std::array<IdxT, Utilities::enum_size<SignalInputsT>()>      NUM_INPUT_VARIABLES{3};

      /// The angle advances at the frequency
      static constexpr InitialDerivative initialDerivative(SignalOutputsT output)
      {
        if (output == SignalOutputsT::theta)
        {
          return InitialDerivative::model;
        }
        return InitialDerivative::waveform;
      }

      explicit Pmu(const ModelDataT& data);

      Model::ConfigurationChecks verify() const override;
      int                        initialize() override;
      int                        tagDifferentiable() override;
      int                        setAbsoluteTolerance(RealT rel_tol) override;

      int evaluateResidual() override;
      int evaluateJacobian() override;

      template <typename T>
      [[gnu::always_inline]] void internalResidual(const T* y, const T* yp, const T* w, const T* wp, T* f) const;

      template <typename T>
      [[gnu::always_inline]] void externalResidual(const T* y, const T* yp, const T* w, const T* wp, T* f) const;

    private:
      using InitialState = typename ComponentT::InitialState;
      int checkInitialState(std::span<InitialState> state) override;

      void initializeMonitor();
      void setInitialValues(const ModelDataT& data);

      InitialValue<RealT> i_;
      RealT               vrms_{ZERO<RealT>};
      RealT               theta_{ZERO<RealT>};
      RealT               omega_{ZERO<RealT>};
      RealT               p_{ZERO<RealT>};
      RealT               q_{ZERO<RealT>};
      RealT               power_scale_{ZERO<RealT>}; ///< Sum of the magnitudes of the initial phase powers

      PllEquations<RealT> pll_;
    };
  } // namespace EMT
} // namespace GridKit
