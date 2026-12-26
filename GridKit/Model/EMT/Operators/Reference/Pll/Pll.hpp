/**
 * @file Pll.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT phase-locked loop.
 */

#pragma once

#include <array>
#include <cstddef>
#include <string_view>

#include <GridKit/Model/EMT/Bus/Bus.hpp>
#include <GridKit/Model/EMT/Component.hpp>
#include <GridKit/Model/EMT/Operators/Reference/Pll/PllData.hpp>
#include <GridKit/Model/EMT/Operators/Reference/Pll/PllEquations.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Internal variables of a `Pll`, each of size 1
    enum class PllInternalVariables : size_t
    {
      theta, ///< Angle [rad]
      x,     ///< Integrator state [rad/s]
      omega, ///< Frequency [rad/s]
    };

    /// Synchronous-reference-frame PLL on a three-phase bus
    template <typename scalar_type, typename index_type>
    class Pll final : public Component<scalar_type, index_type>
    {
      using ComponentT = Component<scalar_type, index_type>;
      using IdxT       = index_type;
      using RealT      = typename ComponentT::RealT;

    public:
      using ModelDataT            = PllData<RealT, IdxT>;
      using InternalVariablesT    = PllInternalVariables;
      using BusesT                = PllBuses;
      using SignalInputsT         = Utilities::EmptyEnum;
      using SignalOutputsT        = PllSignalOutputs;
      using MonitorableVariablesT = PllMonitorableVariables;

      static constexpr const auto&      MANIFEST   = PLL_MANIFEST;
      static constexpr std::string_view CLASS_NAME = MANIFEST.class_name;
      static constexpr std::array       SIGNAL_OUTPUTS{InternalVariablesT::theta, InternalVariablesT::omega};

      static constexpr std::array<IdxT, Utilities::enum_size<InternalVariablesT>()> NUM_INTERNAL_VARIABLES{1, 1, 1};
      static constexpr std::array<IdxT, Utilities::enum_size<BusesT>()>             NUM_BUS_VARIABLES{3};
      static constexpr std::array<IdxT, Utilities::enum_size<SignalInputsT>()>      NUM_INPUT_VARIABLES{};

      /// The angle advances at the frequency
      static constexpr InitialDerivative initialDerivative(SignalOutputsT output)
      {
        if (output == SignalOutputsT::theta)
        {
          return InitialDerivative::model;
        }
        return InitialDerivative::waveform;
      }

      explicit Pll(const ModelDataT& data);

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

      RealT theta_{ZERO<RealT>};
      RealT omega_{ZERO<RealT>};

      PllEquations<RealT> pll_;
    };
  } // namespace EMT
} // namespace GridKit
