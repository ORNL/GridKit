/**
 * @file Esac8b.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the ESAC8B exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESAC8B/Esac8bData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Esac8b`.
      enum class Esac8bInternalVariables : size_t
      {
        EFD,  ///< \f$E_\mathrm{fd}\f$ Field voltage
        VC,   ///< \f$V_C\f$ Filtered terminal voltage
        XD,   ///< \f$x_D\f$ Regulator derivative state
        XI,   ///< \f$x_I\f$ Regulator integral state
        VR,   ///< \f$VREAL\f$ Amplifier output
        EV,   ///< \f$e_V\f$ Voltage error
        VPID, ///< \f$V_\mathrm{PID}\f$ PID regulator output
      };

      /// External variables of a `Esac8b`.
      enum class Esac8bExternalVariables : size_t
      {
        VREF, ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,   ///< \f$V_S\f$ Stabilizer input signal
        VUEL, ///< \f$V_\mathrm{uel}\f$ Under-excitation limiter input
        VOEL, ///< \f$V_\mathrm{oel}\f$ Over-excitation limiter input
        VREAL,
        VIMAG,
      };

      enum class Esac8bCouplingTerms : size_t
      {
      };

      /**
       * @brief Basler DECS excitation-system model with a PID voltage regulator.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Esac8b : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Esac8bData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Esac8b, Esac8bData>;

        static constexpr auto EFD  = static_cast<size_t>(Esac8bInternalVariables::EFD);
        static constexpr auto VC   = static_cast<size_t>(Esac8bInternalVariables::VC);
        static constexpr auto XD   = static_cast<size_t>(Esac8bInternalVariables::XD);
        static constexpr auto XI   = static_cast<size_t>(Esac8bInternalVariables::XI);
        static constexpr auto VR   = static_cast<size_t>(Esac8bInternalVariables::VR);
        static constexpr auto EV   = static_cast<size_t>(Esac8bInternalVariables::EV);
        static constexpr auto VPID = static_cast<size_t>(Esac8bInternalVariables::VPID);

        static constexpr auto VREF  = static_cast<size_t>(Esac8bExternalVariables::VREF);
        static constexpr auto VS    = static_cast<size_t>(Esac8bExternalVariables::VS);
        static constexpr auto VUEL  = static_cast<size_t>(Esac8bExternalVariables::VUEL);
        static constexpr auto VOEL  = static_cast<size_t>(Esac8bExternalVariables::VOEL);
        static constexpr auto VREAL = static_cast<size_t>(Esac8bExternalVariables::VREAL);
        static constexpr auto VIMAG = static_cast<size_t>(Esac8bExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = ESAC8B_MANIFEST;

        explicit Esac8b(const ModelDataT& data);
        ~Esac8b() override;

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
        RealT vref_{ZERO<RealT>};
        RealT vs_{ZERO<RealT>};
        RealT vuel_{ZERO<RealT>};
        RealT voel_{ZERO<RealT>};
        RealT Tr_{ZERO<RealT>};
        RealT Kpr_{static_cast<RealT>(80.0)};
        RealT Kir_{static_cast<RealT>(5.0)};
        RealT Kdr_{static_cast<RealT>(10.0)};
        RealT Td_{static_cast<RealT>(0.1)};
        RealT Ka_{ONE<RealT>};
        RealT Ta_{ZERO<RealT>};
        RealT Vrmax_{static_cast<RealT>(35.0)};
        RealT Vrmin_{ZERO<RealT>};
        RealT Te_{static_cast<RealT>(1.2)};
        RealT Ke_{ONE<RealT>};
        RealT E1_{static_cast<RealT>(6.5)};
        RealT SE1_{static_cast<RealT>(0.3)};
        RealT E2_{static_cast<RealT>(9.0)};
        RealT SE2_{static_cast<RealT>(3.0)};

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
