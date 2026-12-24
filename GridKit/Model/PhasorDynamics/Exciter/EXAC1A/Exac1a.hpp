/**
 * @file Exac1a.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the EXAC1A exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXAC1A/Exac1aData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Exac1a`.
      enum class Exac1aInternalVariables : size_t
      {
        VE,    ///< \f$V_E\f$ Alternator voltage behind commutation
        VC,    ///< \f$V_C\f$ Filtered terminal voltage
        VR,    ///< \f$VREAL\f$ Voltage-regulator output
        XLL,   ///< \f$x_\mathrm{LL}\f$ Lead-lag state
        XF,    ///< \f$x_F\f$ Rate feedback state
        EV,    ///< \f$e_V\f$ Voltage error
        VFE,   ///< \f$V_\mathrm{FE}\f$ Exciter field-current feedback
        VRECT, ///< \f$V_\mathrm{rect}\f$ Rectifier output voltage
        EFD,   ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External variables of a `Exac1a`.
      enum class Exac1aExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        IFD,   ///< \f$I_\mathrm{fd}\f$ Machine field current
        VREF,  ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,    ///< \f$V_S\f$ Stabilizer input signal
        VUEL,  ///< \f$V_\mathrm{uel}\f$ Under-excitation limiter input
        VOEL,  ///< \f$V_\mathrm{oel}\f$ Over-excitation limiter input
        VREAL,
        VIMAG,
      };

      enum class Exac1aCouplingTerms : size_t
      {
      };

      /**
       * @brief Modified IEEE type AC1 alternator-rectifier excitation-system model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Exac1a : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Exac1aData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Exac1a, Exac1aData>;

        static constexpr auto VE    = static_cast<size_t>(Exac1aInternalVariables::VE);
        static constexpr auto VC    = static_cast<size_t>(Exac1aInternalVariables::VC);
        static constexpr auto VR    = static_cast<size_t>(Exac1aInternalVariables::VR);
        static constexpr auto XLL   = static_cast<size_t>(Exac1aInternalVariables::XLL);
        static constexpr auto XF    = static_cast<size_t>(Exac1aInternalVariables::XF);
        static constexpr auto EV    = static_cast<size_t>(Exac1aInternalVariables::EV);
        static constexpr auto VFE   = static_cast<size_t>(Exac1aInternalVariables::VFE);
        static constexpr auto VRECT = static_cast<size_t>(Exac1aInternalVariables::VRECT);
        static constexpr auto EFD   = static_cast<size_t>(Exac1aInternalVariables::EFD);

        static constexpr auto OMEGA = static_cast<size_t>(Exac1aExternalVariables::OMEGA);
        static constexpr auto IFD   = static_cast<size_t>(Exac1aExternalVariables::IFD);
        static constexpr auto VREF  = static_cast<size_t>(Exac1aExternalVariables::VREF);
        static constexpr auto VS    = static_cast<size_t>(Exac1aExternalVariables::VS);
        static constexpr auto VUEL  = static_cast<size_t>(Exac1aExternalVariables::VUEL);
        static constexpr auto VOEL  = static_cast<size_t>(Exac1aExternalVariables::VOEL);
        static constexpr auto VREAL = static_cast<size_t>(Exac1aExternalVariables::VREAL);
        static constexpr auto VIMAG = static_cast<size_t>(Exac1aExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = EXAC1A_MANIFEST;

        explicit Exac1a(const ModelDataT& data);
        ~Exac1a() override;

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
        RealT speed_{ZERO<RealT>};
        RealT ifd_{ZERO<RealT>};
        RealT vref_{ZERO<RealT>};
        RealT vs_{ZERO<RealT>};
        RealT vuel_{ZERO<RealT>};
        RealT voel_{ZERO<RealT>};
        RealT Tr_{ZERO<RealT>};
        RealT Tb_{ZERO<RealT>};
        RealT Tc_{ZERO<RealT>};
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
        bool  Spdmlt_{false};

        /// Derived from the parameters and the initial operating point
        RealT SA_{ZERO<RealT>};
        RealT SB_{ZERO<RealT>};
        RealT spd_on_{ZERO<RealT>};
        RealT vuel_on_{ZERO<RealT>};
        RealT voel_on_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
