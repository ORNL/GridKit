/**
 * @file DcDc.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT DC-DC converter.
 */

#pragma once

#include <array>
#include <cstddef>
#include <string_view>

#include <GridKit/Model/EMT/Bus/Bus.hpp>
#include <GridKit/Model/EMT/Component.hpp>
#include <GridKit/Model/EMT/Component/Converter/DcDc/DcDcData.hpp>
#include <GridKit/Model/EMT/Operators/Modulation/PWM/Pwm.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Internal variables of a `DcDc`
    enum class DcDcInternalVariables : size_t
    {
      i, ///< Inductor current toward the switches [A]
      s, ///< Switching function of the upper switch
    };

    /// Half-bridge DC-DC converter with a low-side inductor
    template <typename scalar_type, typename index_type>
    class DcDc final : public Component<scalar_type, index_type>
    {
      using ComponentT = Component<scalar_type, index_type>;
      using IdxT       = index_type;
      using RealT      = typename ComponentT::RealT;

    public:
      using ModelDataT            = DcDcData<RealT, IdxT>;
      using InternalVariablesT    = DcDcInternalVariables;
      using BusesT                = DcDcBuses;
      using SignalInputsT         = DcDcSignalInputs;
      using SignalOutputsT        = DcDcSignalOutputs;
      using MonitorableVariablesT = DcDcMonitorableVariables;

      static constexpr const auto&      MANIFEST   = DCDC_MANIFEST;
      static constexpr std::string_view CLASS_NAME = MANIFEST.class_name;
      static constexpr std::array       SIGNAL_OUTPUTS{InternalVariablesT::i};

      static constexpr std::array<IdxT, Utilities::enum_size<InternalVariablesT>()> NUM_INTERNAL_VARIABLES{1, 1};
      static constexpr std::array<IdxT, Utilities::enum_size<BusesT>()>             NUM_BUS_VARIABLES{1, 1, 1};
      static constexpr std::array<IdxT, Utilities::enum_size<SignalInputsT>()>      NUM_INPUT_VARIABLES{1};

      explicit DcDc(const ModelDataT& data);

      /// The switches determine the derivative of the inductor current
      static constexpr InitialDerivative initialDerivative(SignalOutputsT)
      {
        return InitialDerivative::model;
      }

      Model::ConfigurationChecks verify() const override;
      int                        initialize() override;
      int                        tagDifferentiable() override;
      int                        setAbsoluteTolerance(RealT rel_tol) override;

      int evaluateResidual() override;
      int evaluateJacobian() override;

      template <PwmSeries series, typename T>
      [[gnu::always_inline]] void internalResidual(const T* y, const T* yp, const T* w, const T* wp, T* f) const;

      template <typename T>
      [[gnu::always_inline]] void externalResidual(const T* y, const T* yp, const T* w, const T* wp, T* f) const;

    private:
      using InitialState = typename ComponentT::InitialState;
      int checkInitialState(std::span<InitialState> state) override;

      void initializeMonitor();
      void setInitialValues(const ModelDataT& data);

      RealT duty_{ZERO<RealT>};
      RealT i_{ZERO<RealT>};

      static constexpr IdxT I    = static_cast<IdxT>(InternalVariablesT::i);
      static constexpr IdxT S    = static_cast<IdxT>(InternalVariablesT::s);
      static constexpr IdxT VPOS = static_cast<IdxT>(BusesT::vpos);
      static constexpr IdxT VNEG = static_cast<IdxT>(BusesT::vneg);
      static constexpr IdxT VLOW = static_cast<IdxT>(BusesT::vlow);
      static constexpr IdxT DUTY = static_cast<IdxT>(NUM_BUS_VARIABLES.size());

      RealT R_{ZERO<RealT>}; ///< Inductor resistance [ohm]
      RealT L_{ZERO<RealT>}; ///< Inductance [H]

      Pwm<RealT, IdxT, 1> pwm_; ///< Pulse-width modulation of the leg
    };
  } // namespace EMT
} // namespace GridKit
