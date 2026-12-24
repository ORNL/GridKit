/**
 * @file Exac3.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the EXAC3 exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXAC3/Exac3Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Exac3`.
      enum class Exac3InternalVariables : size_t
      {
        VE,    ///< \f$V_E\f$ Alternator voltage behind commutation
        VC,    ///< \f$V_C\f$ Filtered terminal voltage
        VA,    ///< \f$V_A\f$ Voltage-regulator output
        XLL,   ///< \f$x_\mathrm{LL}\f$ Lead-lag state
        XF,    ///< \f$x_F\f$ Rate feedback state
        EV,    ///< \f$e_V\f$ Voltage error
        VR,    ///< \f$VREAL\f$ Exciter field voltage
        VFE,   ///< \f$V_\mathrm{FE}\f$ Exciter field-current feedback
        VRECT, ///< \f$V_\mathrm{rect}\f$ Rectifier output voltage
        EFD,   ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External variables of a `Exac3`.
      enum class Exac3ExternalVariables : size_t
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

      enum class Exac3CouplingTerms : size_t
      {
      };

      /**
       * @brief IEEE type AC3 self-excited alternator-rectifier excitation-system model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Exac3 : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Exac3Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Exac3, Exac3Data>;

        static constexpr auto VE    = static_cast<size_t>(Exac3InternalVariables::VE);
        static constexpr auto VC    = static_cast<size_t>(Exac3InternalVariables::VC);
        static constexpr auto VA    = static_cast<size_t>(Exac3InternalVariables::VA);
        static constexpr auto XLL   = static_cast<size_t>(Exac3InternalVariables::XLL);
        static constexpr auto XF    = static_cast<size_t>(Exac3InternalVariables::XF);
        static constexpr auto EV    = static_cast<size_t>(Exac3InternalVariables::EV);
        static constexpr auto VR    = static_cast<size_t>(Exac3InternalVariables::VR);
        static constexpr auto VFE   = static_cast<size_t>(Exac3InternalVariables::VFE);
        static constexpr auto VRECT = static_cast<size_t>(Exac3InternalVariables::VRECT);
        static constexpr auto EFD   = static_cast<size_t>(Exac3InternalVariables::EFD);

        static constexpr auto OMEGA = static_cast<size_t>(Exac3ExternalVariables::OMEGA);
        static constexpr auto IFD   = static_cast<size_t>(Exac3ExternalVariables::IFD);
        static constexpr auto VREF  = static_cast<size_t>(Exac3ExternalVariables::VREF);
        static constexpr auto VS    = static_cast<size_t>(Exac3ExternalVariables::VS);
        static constexpr auto VUEL  = static_cast<size_t>(Exac3ExternalVariables::VUEL);
        static constexpr auto VOEL  = static_cast<size_t>(Exac3ExternalVariables::VOEL);
        static constexpr auto VREAL = static_cast<size_t>(Exac3ExternalVariables::VREAL);
        static constexpr auto VIMAG = static_cast<size_t>(Exac3ExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = EXAC3_MANIFEST;

        explicit Exac3(const ModelDataT& data);
        ~Exac3() override;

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
        RealT Vfemax_{static_cast<RealT>(16.0)};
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
