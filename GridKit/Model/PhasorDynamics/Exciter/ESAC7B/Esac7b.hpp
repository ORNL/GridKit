/**
 * @file Esac7b.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the ESAC7B exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESAC7B/Esac7bData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Esac7b`.
      enum class Esac7bInternalVariables : size_t
      {
        VE,    ///< \f$V_E\f$ Alternator voltage behind commutation
        VC,    ///< \f$V_C\f$ Filtered terminal voltage
        XR,    ///< \f$x_R\f$ Voltage-regulator integral state
        XD,    ///< \f$x_D\f$ Voltage-regulator derivative state
        XA,    ///< \f$x_A\f$ Amplifier integral state
        XF,    ///< \f$x_F\f$ Rate feedback state
        EV,    ///< \f$e_V\f$ Voltage error
        VPID,  ///< \f$V_\mathrm{PID}\f$ Voltage-regulator output
        EA,    ///< \f$e_A\f$ Amplifier error
        VA,    ///< \f$V_A\f$ Amplifier output
        VR,    ///< \f$VREAL\f$ Exciter field voltage
        VFE,   ///< \f$V_\mathrm{FE}\f$ Exciter field-current feedback
        VRECT, ///< \f$V_\mathrm{rect}\f$ Rectifier output voltage
        EFD,   ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External variables of a `Esac7b`.
      enum class Esac7bExternalVariables : size_t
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

      enum class Esac7bCouplingTerms : size_t
      {
      };

      /**
       * @brief IEEE AC7B alternator-rectifier excitation-system model with PID and PI regulators.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Esac7b : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Esac7bData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Esac7b, Esac7bData>;

        static constexpr auto VE    = static_cast<size_t>(Esac7bInternalVariables::VE);
        static constexpr auto VC    = static_cast<size_t>(Esac7bInternalVariables::VC);
        static constexpr auto XR    = static_cast<size_t>(Esac7bInternalVariables::XR);
        static constexpr auto XD    = static_cast<size_t>(Esac7bInternalVariables::XD);
        static constexpr auto XA    = static_cast<size_t>(Esac7bInternalVariables::XA);
        static constexpr auto XF    = static_cast<size_t>(Esac7bInternalVariables::XF);
        static constexpr auto EV    = static_cast<size_t>(Esac7bInternalVariables::EV);
        static constexpr auto VPID  = static_cast<size_t>(Esac7bInternalVariables::VPID);
        static constexpr auto EA    = static_cast<size_t>(Esac7bInternalVariables::EA);
        static constexpr auto VA    = static_cast<size_t>(Esac7bInternalVariables::VA);
        static constexpr auto VR    = static_cast<size_t>(Esac7bInternalVariables::VR);
        static constexpr auto VFE   = static_cast<size_t>(Esac7bInternalVariables::VFE);
        static constexpr auto VRECT = static_cast<size_t>(Esac7bInternalVariables::VRECT);
        static constexpr auto EFD   = static_cast<size_t>(Esac7bInternalVariables::EFD);

        static constexpr auto OMEGA = static_cast<size_t>(Esac7bExternalVariables::OMEGA);
        static constexpr auto IFD   = static_cast<size_t>(Esac7bExternalVariables::IFD);
        static constexpr auto VREF  = static_cast<size_t>(Esac7bExternalVariables::VREF);
        static constexpr auto VS    = static_cast<size_t>(Esac7bExternalVariables::VS);
        static constexpr auto VUEL  = static_cast<size_t>(Esac7bExternalVariables::VUEL);
        static constexpr auto VOEL  = static_cast<size_t>(Esac7bExternalVariables::VOEL);
        static constexpr auto VREAL = static_cast<size_t>(Esac7bExternalVariables::VREAL);
        static constexpr auto VIMAG = static_cast<size_t>(Esac7bExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = ESAC7B_MANIFEST;

        explicit Esac7b(const ModelDataT& data);
        ~Esac7b() override;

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
        RealT Kpr_{static_cast<RealT>(4.24)};
        RealT Kir_{static_cast<RealT>(4.24)};
        RealT Kdr_{ZERO<RealT>};
        RealT Tdr_{ZERO<RealT>};
        RealT Vrmax_{static_cast<RealT>(5.79)};
        RealT Vrmin_{static_cast<RealT>(-5.79)};
        RealT Kpa_{static_cast<RealT>(65.36)};
        RealT Kia_{static_cast<RealT>(59.69)};
        RealT VaMax_{ONE<RealT>};
        RealT VaMin_{static_cast<RealT>(-0.95)};
        RealT Kp_{static_cast<RealT>(4.96)};
        RealT Kl_{static_cast<RealT>(10.0)};
        RealT Te_{static_cast<RealT>(1.1)};
        RealT Vfemax_{static_cast<RealT>(6.9)};
        RealT Vemin_{ZERO<RealT>};
        RealT Ke_{ONE<RealT>};
        RealT Kc_{static_cast<RealT>(0.18)};
        RealT Kd_{static_cast<RealT>(0.02)};
        RealT KF1_{static_cast<RealT>(0.212)};
        RealT KF2_{ZERO<RealT>};
        RealT KF3_{ZERO<RealT>};
        RealT Tf_{ONE<RealT>};
        RealT E1_{static_cast<RealT>(6.3)};
        RealT SE1_{static_cast<RealT>(0.44)};
        RealT E2_{static_cast<RealT>(3.02)};
        RealT SE2_{static_cast<RealT>(0.075)};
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
