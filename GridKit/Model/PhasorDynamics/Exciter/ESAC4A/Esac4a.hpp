/**
 * @file Esac4a.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the ESAC4A exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESAC4A/Esac4aData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Esac4a`.
      enum class Esac4aInternalVariables : size_t
      {
        VR,  ///< \f$VREAL\f$ Voltage-regulator output
        VC,  ///< \f$V_C\f$ Filtered terminal voltage
        XLL, ///< \f$x_\mathrm{LL}\f$ Lead-lag state
        VI,  ///< \f$VIMAG\f$ Limited voltage error
        EFD, ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External variables of a `Esac4a`.
      enum class Esac4aExternalVariables : size_t
      {
        IFD,  ///< \f$I_\mathrm{fd}\f$ Machine field current
        VREF, ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,   ///< \f$V_S\f$ Stabilizer input signal
        VUEL, ///< \f$V_\mathrm{uel}\f$ Under-excitation limiter input
        VOEL, ///< \f$V_\mathrm{oel}\f$ Over-excitation limiter input
        VREAL,
        VIMAG,
      };

      enum class Esac4aCouplingTerms : size_t
      {
      };

      /**
       * @brief IEEE AC4A alternator-supplied controlled-rectifier excitation-system model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Esac4a : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Esac4aData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Esac4a, Esac4aData>;

        static constexpr auto VR  = static_cast<size_t>(Esac4aInternalVariables::VR);
        static constexpr auto VC  = static_cast<size_t>(Esac4aInternalVariables::VC);
        static constexpr auto XLL = static_cast<size_t>(Esac4aInternalVariables::XLL);
        static constexpr auto VI  = static_cast<size_t>(Esac4aInternalVariables::VI);
        static constexpr auto EFD = static_cast<size_t>(Esac4aInternalVariables::EFD);

        static constexpr auto IFD   = static_cast<size_t>(Esac4aExternalVariables::IFD);
        static constexpr auto VREF  = static_cast<size_t>(Esac4aExternalVariables::VREF);
        static constexpr auto VS    = static_cast<size_t>(Esac4aExternalVariables::VS);
        static constexpr auto VUEL  = static_cast<size_t>(Esac4aExternalVariables::VUEL);
        static constexpr auto VOEL  = static_cast<size_t>(Esac4aExternalVariables::VOEL);
        static constexpr auto VREAL = static_cast<size_t>(Esac4aExternalVariables::VREAL);
        static constexpr auto VIMAG = static_cast<size_t>(Esac4aExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = ESAC4A_MANIFEST;

        explicit Esac4a(const ModelDataT& data);
        ~Esac4a() override;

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
        RealT ifd_{ZERO<RealT>};
        RealT vref_{ZERO<RealT>};
        RealT vs_{ZERO<RealT>};
        RealT vuel_{ZERO<RealT>};
        RealT voel_{ZERO<RealT>};
        RealT Tr_{ZERO<RealT>};
        RealT ViMax_{static_cast<RealT>(10.0)};
        RealT ViMin_{static_cast<RealT>(-10.0)};
        RealT Tc_{ONE<RealT>};
        RealT Tb_{static_cast<RealT>(10.0)};
        RealT Ka_{static_cast<RealT>(200.0)};
        RealT Ta_{static_cast<RealT>(0.015)};
        RealT Vrmax_{static_cast<RealT>(5.64)};
        RealT Vrmin_{static_cast<RealT>(-4.53)};
        RealT Kc_{ZERO<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT vuel_on_{ZERO<RealT>};
        RealT voel_on_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
