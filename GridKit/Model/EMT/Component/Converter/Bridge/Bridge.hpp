/**
 * @file Bridge.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT two-level converter.
 */

#pragma once

#include <array>
#include <cstddef>
#include <numbers>
#include <string_view>

#include <GridKit/Model/EMT/Bus/Bus.hpp>
#include <GridKit/Model/EMT/Component.hpp>
#include <GridKit/Model/EMT/Component/Converter/Bridge/BridgeData.hpp>
#include <GridKit/Model/EMT/Operators/Modulation/PWM/Pwm.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Internal variables of a `Bridge`, of one converter
    enum class BridgeInternalVariables : size_t
    {
      i,    ///< Converter-side currents, size 3 [A]
      vo,   ///< Capacitor voltages, size 3 [V]
      ig,   ///< Grid-side currents into the bus, size 3 [A]
      s,    ///< Switching function of the upper switch of each leg
      idq,  ///< Converter-side currents, d then q [A]
      vodq, ///< Capacitor voltages, d then q [V]
    };

    /// Three-phase two-level converter with an LCL filter
    template <typename scalar_type, typename index_type>
    class Bridge final : public Component<scalar_type, index_type>
    {
      using ComponentT = Component<scalar_type, index_type>;
      using IdxT       = index_type;
      using RealT      = typename ComponentT::RealT;

    public:
      using ModelDataT            = BridgeData<RealT, IdxT>;
      using InternalVariablesT    = BridgeInternalVariables;
      using BusesT                = BridgeBuses;
      using SignalInputsT         = BridgeSignalInputs;
      using SignalOutputsT        = BridgeSignalOutputs;
      using MonitorableVariablesT = BridgeMonitorableVariables;

      static constexpr const auto&      MANIFEST   = BRIDGE_MANIFEST;
      static constexpr std::string_view CLASS_NAME = MANIFEST.class_name;
      static constexpr std::array       SIGNAL_OUTPUTS{InternalVariablesT::ig, InternalVariablesT::idq, InternalVariablesT::vodq};

      static constexpr size_t LEGS{ModelDataT::LEGS};

      static constexpr std::array<IdxT, Utilities::enum_size<InternalVariablesT>()> NUM_INTERNAL_VARIABLES{LEGS, LEGS, LEGS, LEGS, 2, 2};
      static constexpr std::array<IdxT, Utilities::enum_size<BusesT>()>             NUM_BUS_VARIABLES{LEGS, 1, 1};
      static constexpr std::array<IdxT, Utilities::enum_size<SignalInputsT>()>      NUM_INPUT_VARIABLES{1, 2};

      explicit Bridge(const ModelDataT& data);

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

      template <typename T>
      [[gnu::always_inline]] void modulation(T theta, const T* mdq, T* m) const;

      RealT                theta_{ZERO<RealT>};
      std::array<RealT, 2> mdq_{};
      InitialValue<RealT>  i_;
      InitialValue<RealT>  vo_;
      InitialValue<RealT>  ig_;

      // Local indices of the internal variables, in BridgeInternalVariables order
      static constexpr IdxT I   = 0;
      static constexpr IdxT VO  = I + NUM_INTERNAL_VARIABLES[static_cast<size_t>(InternalVariablesT::i)];
      static constexpr IdxT IG  = VO + NUM_INTERNAL_VARIABLES[static_cast<size_t>(InternalVariablesT::vo)];
      static constexpr IdxT S   = IG + NUM_INTERNAL_VARIABLES[static_cast<size_t>(InternalVariablesT::ig)];
      static constexpr IdxT ID  = S + NUM_INTERNAL_VARIABLES[static_cast<size_t>(InternalVariablesT::s)];
      static constexpr IdxT IQ  = ID + 1;
      static constexpr IdxT VOD = ID + NUM_INTERNAL_VARIABLES[static_cast<size_t>(InternalVariablesT::idq)];
      static constexpr IdxT VOQ = VOD + 1;

      // Offsets of the external values: the buses, then the signal inputs in BridgeSignalInputs order
      static constexpr IdxT BUS   = 0;
      static constexpr IdxT VPOS  = BUS + NUM_BUS_VARIABLES[static_cast<size_t>(BusesT::bus)];
      static constexpr IdxT VNEG  = VPOS + NUM_BUS_VARIABLES[static_cast<size_t>(BusesT::vpos)];
      static constexpr IdxT THETA = VNEG + NUM_BUS_VARIABLES[static_cast<size_t>(BusesT::vneg)];
      static constexpr IdxT MDQ   = THETA + NUM_INPUT_VARIABLES[static_cast<size_t>(SignalInputsT::theta)];

      /// Angle of each leg from the d axis at `theta` zero [rad]
      static constexpr std::array<RealT, LEGS> GAMMA{ZERO<RealT>,
                                                     -TWO<RealT>* std::numbers::pi_v<RealT> / THREE<RealT>,
                                                     TWO<RealT>*  std::numbers::pi_v<RealT> / THREE<RealT>};

      RealT Np_{ZERO<RealT>}; ///< Number of identical converters in parallel
      RealT Rs_{ZERO<RealT>}; ///< Converter-side resistance [ohm]
      RealT Ls_{ZERO<RealT>}; ///< Converter-side inductance [H]
      RealT C_{ZERO<RealT>};  ///< Filter capacitance [F]
      RealT G_{ZERO<RealT>};  ///< Conductance in parallel with the filter capacitor [S]
      RealT Rd_{ZERO<RealT>}; ///< Damping resistance in series with the filter capacitor [ohm]
      RealT Rg_{ZERO<RealT>}; ///< Grid-side resistance [ohm]
      RealT Lg_{ZERO<RealT>}; ///< Grid-side inductance [H]

      Pwm<RealT, IdxT, LEGS> pwm_; ///< Pulse-width modulation of the legs
    };
  } // namespace EMT
} // namespace GridKit
