/**
 * @file Esac8bge.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the ESAC8BGE exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESAC8BGE/Esac8bgeData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Esac8bge`.
      enum class Esac8bgeInternalVariables : size_t
      {
        VE,    ///< \f$V_E\f$ Alternator voltage behind commutation
        VC,    ///< \f$V_C\f$ Filtered terminal voltage
        XR,    ///< \f$x_R\f$ PID regulator integral state
        XD,    ///< \f$x_D\f$ PID regulator derivative state
        VR,    ///< \f$VREAL\f$ Amplifier output
        VFE,   ///< \f$V_\mathrm{FE}\f$ Exciter field-current feedback
        VRECT, ///< \f$V_\mathrm{rect}\f$ Rectifier output voltage
        EFD,   ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External variables of a `Esac8bge`.
      enum class Esac8bgeExternalVariables : size_t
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

      enum class Esac8bgeCouplingTerms : size_t
      {
      };

      /**
       * @brief IEEE AC8B excitation-system model with optional speed multiplier and terminal-voltage limits.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Esac8bge : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Esac8bgeData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Esac8bge, Esac8bgeData>;

        static constexpr auto VE    = static_cast<size_t>(Esac8bgeInternalVariables::VE);
        static constexpr auto VC    = static_cast<size_t>(Esac8bgeInternalVariables::VC);
        static constexpr auto XR    = static_cast<size_t>(Esac8bgeInternalVariables::XR);
        static constexpr auto XD    = static_cast<size_t>(Esac8bgeInternalVariables::XD);
        static constexpr auto VR    = static_cast<size_t>(Esac8bgeInternalVariables::VR);
        static constexpr auto VFE   = static_cast<size_t>(Esac8bgeInternalVariables::VFE);
        static constexpr auto VRECT = static_cast<size_t>(Esac8bgeInternalVariables::VRECT);
        static constexpr auto EFD   = static_cast<size_t>(Esac8bgeInternalVariables::EFD);

        static constexpr auto OMEGA = static_cast<size_t>(Esac8bgeExternalVariables::OMEGA);
        static constexpr auto IFD   = static_cast<size_t>(Esac8bgeExternalVariables::IFD);
        static constexpr auto VREF  = static_cast<size_t>(Esac8bgeExternalVariables::VREF);
        static constexpr auto VS    = static_cast<size_t>(Esac8bgeExternalVariables::VS);
        static constexpr auto VUEL  = static_cast<size_t>(Esac8bgeExternalVariables::VUEL);
        static constexpr auto VOEL  = static_cast<size_t>(Esac8bgeExternalVariables::VOEL);
        static constexpr auto VREAL = static_cast<size_t>(Esac8bgeExternalVariables::VREAL);
        static constexpr auto VIMAG = static_cast<size_t>(Esac8bgeExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = ESAC8BGE_MANIFEST;

        explicit Esac8bge(const ModelDataT& data);
        ~Esac8bge() override;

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
        RealT Kpr_{static_cast<RealT>(80.0)};
        RealT Kir_{static_cast<RealT>(5.0)};
        RealT Kdr_{static_cast<RealT>(10.0)};
        RealT Tdr_{static_cast<RealT>(0.1)};
        RealT Vrmax_{static_cast<RealT>(35.0)};
        RealT Vrmin_{ZERO<RealT>};
        RealT Ka_{ONE<RealT>};
        RealT Ta_{static_cast<RealT>(0.01)};
        RealT Te_{static_cast<RealT>(1.2)};
        RealT Vfemax_{static_cast<RealT>(10.0)};
        RealT Vemin_{ZERO<RealT>};
        RealT Ke_{ONE<RealT>};
        RealT Kc_{static_cast<RealT>(0.55)};
        RealT Kd_{static_cast<RealT>(1.1)};
        RealT E1_{static_cast<RealT>(6.5)};
        RealT SE1_{static_cast<RealT>(0.3)};
        RealT E2_{static_cast<RealT>(9.0)};
        RealT SE2_{static_cast<RealT>(3.0)};
        bool  VTMult_{false};
        bool  Spdmlt_{false};

        /// Derived from the parameters and the initial operating point
        RealT SA_{ZERO<RealT>};
        RealT SB_{ZERO<RealT>};
        RealT vt_on_{ZERO<RealT>};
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
