/**
 * @file Exac3a.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the EXAC3A exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXAC3A/Exac3aData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Exac3a`.
      enum class Exac3aInternalVariables : size_t
      {
        VE,     ///< \f$V_E\f$ Alternator voltage behind commutation
        VC,     ///< \f$V_C\f$ Filtered terminal voltage
        VA,     ///< \f$V_A\f$ Voltage-regulator output
        XLL,    ///< \f$x_\mathrm{LL}\f$ Lead-lag state
        XF,     ///< \f$x_F\f$ Rate feedback state
        EV,     ///< \f$e_V\f$ Voltage error
        VR,     ///< \f$VREAL\f$ Exciter field voltage
        VFE,    ///< \f$V_\mathrm{FE}\f$ Exciter field-current feedback
        VFEMAX, ///< \f$V_\mathrm{FE}^{\max}\f$ Exciter field-current limit
        VRECT,  ///< \f$V_\mathrm{rect}\f$ Rectifier output voltage
        EFD,    ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External variables of a `Exac3a`.
      enum class Exac3aExternalVariables : size_t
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

      enum class Exac3aCouplingTerms : size_t
      {
      };

      /**
       * @brief IEEE type AC3 excitation-system model with a voltage-dependent field-current limit.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Exac3a : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Exac3aData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Exac3a, Exac3aData>;

        static constexpr auto VE     = static_cast<size_t>(Exac3aInternalVariables::VE);
        static constexpr auto VC     = static_cast<size_t>(Exac3aInternalVariables::VC);
        static constexpr auto VA     = static_cast<size_t>(Exac3aInternalVariables::VA);
        static constexpr auto XLL    = static_cast<size_t>(Exac3aInternalVariables::XLL);
        static constexpr auto XF     = static_cast<size_t>(Exac3aInternalVariables::XF);
        static constexpr auto EV     = static_cast<size_t>(Exac3aInternalVariables::EV);
        static constexpr auto VR     = static_cast<size_t>(Exac3aInternalVariables::VR);
        static constexpr auto VFE    = static_cast<size_t>(Exac3aInternalVariables::VFE);
        static constexpr auto VFEMAX = static_cast<size_t>(Exac3aInternalVariables::VFEMAX);
        static constexpr auto VRECT  = static_cast<size_t>(Exac3aInternalVariables::VRECT);
        static constexpr auto EFD    = static_cast<size_t>(Exac3aInternalVariables::EFD);

        static constexpr auto OMEGA = static_cast<size_t>(Exac3aExternalVariables::OMEGA);
        static constexpr auto IFD   = static_cast<size_t>(Exac3aExternalVariables::IFD);
        static constexpr auto VREF  = static_cast<size_t>(Exac3aExternalVariables::VREF);
        static constexpr auto VS    = static_cast<size_t>(Exac3aExternalVariables::VS);
        static constexpr auto VUEL  = static_cast<size_t>(Exac3aExternalVariables::VUEL);
        static constexpr auto VOEL  = static_cast<size_t>(Exac3aExternalVariables::VOEL);
        static constexpr auto VREAL = static_cast<size_t>(Exac3aExternalVariables::VREAL);
        static constexpr auto VIMAG = static_cast<size_t>(Exac3aExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = EXAC3A_MANIFEST;

        explicit Exac3a(const ModelDataT& data);
        ~Exac3a() override;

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

        /// Smooth anti-windup derivative of the limited alternator voltage.
        static __attribute__((always_inline)) inline ScalarT awve(ScalarT vrect, ScalarT vfe, ScalarT f, RealT vlv, ScalarT vfemax);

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
        RealT Ka_{static_cast<RealT>(45.62)};
        RealT Ta_{static_cast<RealT>(0.013)};
        RealT VaMax_{ONE<RealT>};
        RealT VaMin_{static_cast<RealT>(-0.95)};
        RealT Te_{static_cast<RealT>(1.17)};
        RealT Klv_{static_cast<RealT>(0.194)};
        RealT Kr_{static_cast<RealT>(3.77)};
        RealT Kf_{static_cast<RealT>(0.143)};
        RealT Tf_{ONE<RealT>};
        RealT Kn_{static_cast<RealT>(0.05)};
        RealT Efdn_{static_cast<RealT>(2.36)};
        RealT Kc_{static_cast<RealT>(0.104)};
        RealT Kd_{static_cast<RealT>(0.499)};
        RealT Ke_{ONE<RealT>};
        RealT Vlv_{static_cast<RealT>(0.79)};
        RealT E1_{static_cast<RealT>(6.24)};
        RealT SE1_{static_cast<RealT>(1.143)};
        RealT E2_{static_cast<RealT>(4.68)};
        RealT SE2_{static_cast<RealT>(0.1)};
        RealT Kl1_{ONE<RealT>};
        RealT Kfa_{static_cast<RealT>(0.0625)};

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
