/**
 * @file Emac1t.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the EMAC1T exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EMAC1T/Emac1tData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Emac1t`.
      enum class Emac1tInternalVariables : size_t
      {
        VE,  ///< \f$V_E\f$ Alternator voltage behind commutation
        VC,  ///< \f$V_C\f$ Filtered terminal voltage
        VR,  ///< \f$VREAL\f$ Voltage-regulator output
        X34, ///< \f$x_{34}\f$ First regulator lead-lag state
        XF,  ///< \f$x_F\f$ Rate feedback state
        X12, ///< \f$x_{12}\f$ Sensed-voltage lead-lag state
        X56, ///< \f$x_{56}\f$ Second regulator lead-lag state
        XFE, ///< \f$x_\mathrm{FE}\f$ Alternator-voltage rate feedback state
        EV,  ///< \f$e_V\f$ Voltage error
        VFE, ///< \f$V_\mathrm{FE}\f$ Exciter field-current feedback
        EFD, ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External variables of a `Emac1t`.
      enum class Emac1tExternalVariables : size_t
      {
        IFD,  ///< \f$I_\mathrm{fd}\f$ Machine field current
        VREF, ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,   ///< \f$V_S\f$ Stabilizer input signal
        VUEL, ///< \f$V_\mathrm{uel}\f$ Under-excitation limiter input
        VOEL, ///< \f$V_\mathrm{oel}\f$ Over-excitation limiter input
        VREAL,
        VIMAG,
      };

      enum class Emac1tCouplingTerms : size_t
      {
      };

      /**
       * @brief Modified IEEE AC1 alternator-rectifier excitation-system model with three lead-lags.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Emac1t : public Component<scalar_type, index_type>
      {
        using Component<scalar_type, index_type>::size_;
        using Component<scalar_type, index_type>::w_size_;
        using Component<scalar_type, index_type>::h_size_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;
        using Component<scalar_type, index_type>::w_;
        using Component<scalar_type, index_type>::tag_;
        using Component<scalar_type, index_type>::y_indices_;
        using Component<scalar_type, index_type>::w_indices_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = typename Emac1tData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Emac1t, Emac1tData>;

        static constexpr auto VE  = static_cast<size_t>(Emac1tInternalVariables::VE);
        static constexpr auto VC  = static_cast<size_t>(Emac1tInternalVariables::VC);
        static constexpr auto VR  = static_cast<size_t>(Emac1tInternalVariables::VR);
        static constexpr auto X34 = static_cast<size_t>(Emac1tInternalVariables::X34);
        static constexpr auto XF  = static_cast<size_t>(Emac1tInternalVariables::XF);
        static constexpr auto X12 = static_cast<size_t>(Emac1tInternalVariables::X12);
        static constexpr auto X56 = static_cast<size_t>(Emac1tInternalVariables::X56);
        static constexpr auto XFE = static_cast<size_t>(Emac1tInternalVariables::XFE);
        static constexpr auto EV  = static_cast<size_t>(Emac1tInternalVariables::EV);
        static constexpr auto VFE = static_cast<size_t>(Emac1tInternalVariables::VFE);
        static constexpr auto EFD = static_cast<size_t>(Emac1tInternalVariables::EFD);

        static constexpr auto IFD   = static_cast<size_t>(Emac1tExternalVariables::IFD);
        static constexpr auto VREF  = static_cast<size_t>(Emac1tExternalVariables::VREF);
        static constexpr auto VS    = static_cast<size_t>(Emac1tExternalVariables::VS);
        static constexpr auto VUEL  = static_cast<size_t>(Emac1tExternalVariables::VUEL);
        static constexpr auto VOEL  = static_cast<size_t>(Emac1tExternalVariables::VOEL);
        static constexpr auto VREAL = static_cast<size_t>(Emac1tExternalVariables::VREAL);
        static constexpr auto VIMAG = static_cast<size_t>(Emac1tExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = EMAC1T_MANIFEST;

        explicit Emac1t(const ModelDataT& data);
        ~Emac1t() override;

        int  allocate() override final;
        int  initialize() override final;
        int  tagDifferentiable() override final;
        int  setIndices() override final;
        void gather() override final;
        int  evaluateResidual() override final;
        int  evaluateJacobian() override final;

        Model::ConfigurationChecks verify() const override final;

        BusPortsT& getBusPorts()
        {
          return bus_ports_;
        }

        SignalPortsT& getPorts()
        {
          return ports_;
        }

        const Model::VariableMonitorBase* getMonitor() const override;

        __attribute__((always_inline)) inline int evaluateInternalResidual(
            const ScalarT* y,
            const ScalarT* yp,
            const ScalarT* w,
            ScalarT*       f);

      private:
        void initializeParameters(const ModelDataT& data);
        void initializeMonitor();
        void setDerivedParameters();

        RealT efd_{ZERO<RealT>};
        RealT ve_{ZERO<RealT>};
        RealT ifd_{ZERO<RealT>};
        RealT vref_{ZERO<RealT>};
        RealT vs_{ZERO<RealT>};
        RealT vuel_{ZERO<RealT>};
        RealT voel_{ZERO<RealT>};
        RealT Tr_{ZERO<RealT>};
        RealT T4_{ZERO<RealT>};
        RealT T3_{ZERO<RealT>};
        RealT Ka_{static_cast<RealT>(400.0)};
        RealT Ta_{static_cast<RealT>(0.02)};
        RealT Vrmax_{static_cast<RealT>(6.03)};
        RealT Vrmin_{static_cast<RealT>(-5.43)};
        RealT Te_{static_cast<RealT>(0.8)};
        RealT Kf_{static_cast<RealT>(0.03)};
        RealT Tf_{ONE<RealT>};
        RealT Kc_{static_cast<RealT>(0.2)};
        RealT Kd_{static_cast<RealT>(0.38)};
        RealT Ke_{ONE<RealT>};
        RealT E1_{static_cast<RealT>(4.18)};
        RealT SE1_{static_cast<RealT>(0.1)};
        RealT E2_{static_cast<RealT>(3.14)};
        RealT SE2_{static_cast<RealT>(0.03)};
        RealT T6_{ZERO<RealT>};
        RealT T5_{ZERO<RealT>};
        RealT T2_{ZERO<RealT>};
        RealT T1_{ZERO<RealT>};
        RealT Kfe_{ZERO<RealT>};
        RealT Tfe_{ZERO<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT SA_{ZERO<RealT>};
        RealT SB_{ZERO<RealT>};
        RealT vuel_on_{ZERO<RealT>};
        RealT voel_on_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
