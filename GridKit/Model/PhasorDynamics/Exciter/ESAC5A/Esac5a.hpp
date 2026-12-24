/**
 * @file Esac5a.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the ESAC5A exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESAC5A/Esac5aData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Esac5a`.
      enum class Esac5aInternalVariables : size_t
      {
        VE,  ///< \f$V_E\f$ Exciter output voltage
        VC,  ///< \f$V_C\f$ Filtered terminal voltage
        VR,  ///< \f$VREAL\f$ Voltage-regulator output
        XF1, ///< \f$x_\mathrm{F1}\f$ First rate feedback state
        XF2, ///< \f$x_\mathrm{F2}\f$ Second rate feedback state
        EV,  ///< \f$e_V\f$ Voltage error
        EFD, ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External variables of a `Esac5a`.
      enum class Esac5aExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        VREF,  ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,    ///< \f$V_S\f$ Stabilizer input signal
        VUEL,  ///< \f$V_\mathrm{uel}\f$ Under-excitation limiter input
        VOEL,  ///< \f$V_\mathrm{oel}\f$ Over-excitation limiter input
        VREAL,
        VIMAG,
      };

      enum class Esac5aCouplingTerms : size_t
      {
      };

      /**
       * @brief IEEE AC5A simplified rotating-rectifier excitation-system model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Esac5a : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Esac5aData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Esac5a, Esac5aData>;

        static constexpr auto VE  = static_cast<size_t>(Esac5aInternalVariables::VE);
        static constexpr auto VC  = static_cast<size_t>(Esac5aInternalVariables::VC);
        static constexpr auto VR  = static_cast<size_t>(Esac5aInternalVariables::VR);
        static constexpr auto XF1 = static_cast<size_t>(Esac5aInternalVariables::XF1);
        static constexpr auto XF2 = static_cast<size_t>(Esac5aInternalVariables::XF2);
        static constexpr auto EV  = static_cast<size_t>(Esac5aInternalVariables::EV);
        static constexpr auto EFD = static_cast<size_t>(Esac5aInternalVariables::EFD);

        static constexpr auto OMEGA = static_cast<size_t>(Esac5aExternalVariables::OMEGA);
        static constexpr auto VREF  = static_cast<size_t>(Esac5aExternalVariables::VREF);
        static constexpr auto VS    = static_cast<size_t>(Esac5aExternalVariables::VS);
        static constexpr auto VUEL  = static_cast<size_t>(Esac5aExternalVariables::VUEL);
        static constexpr auto VOEL  = static_cast<size_t>(Esac5aExternalVariables::VOEL);
        static constexpr auto VREAL = static_cast<size_t>(Esac5aExternalVariables::VREAL);
        static constexpr auto VIMAG = static_cast<size_t>(Esac5aExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = ESAC5A_MANIFEST;

        explicit Esac5a(const ModelDataT& data);
        ~Esac5a() override;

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
        RealT speed_{ZERO<RealT>};
        RealT vref_{ZERO<RealT>};
        RealT vs_{ZERO<RealT>};
        RealT vuel_{ZERO<RealT>};
        RealT voel_{ZERO<RealT>};
        RealT Tr_{ZERO<RealT>};
        RealT Ka_{static_cast<RealT>(400.0)};
        RealT Ta_{static_cast<RealT>(0.02)};
        RealT Vrmax_{static_cast<RealT>(7.3)};
        RealT Vrmin_{static_cast<RealT>(-7.3)};
        RealT Ke_{ONE<RealT>};
        RealT Te_{static_cast<RealT>(0.8)};
        RealT Kf_{static_cast<RealT>(0.03)};
        RealT Tf1_{ONE<RealT>};
        RealT Tf2_{ZERO<RealT>};
        RealT Tf3_{ZERO<RealT>};
        RealT E1_{static_cast<RealT>(5.6)};
        RealT SE1_{static_cast<RealT>(0.86)};
        RealT E2_{static_cast<RealT>(4.2)};
        RealT SE2_{static_cast<RealT>(0.5)};
        bool  Spdmlt_{false};

        /// Derived from the parameters and the initial operating point
        RealT SA_{ZERO<RealT>};
        RealT SB_{ZERO<RealT>};
        RealT spd_on_{ZERO<RealT>};
        RealT t_lead_{ZERO<RealT>};
        RealT vuel_on_{ZERO<RealT>};
        RealT voel_on_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
