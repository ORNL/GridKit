/**
 * @file Ac8b.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the AC8B exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/AC8B/Ac8bData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Ac8b`.
      enum class Ac8bInternalVariables : size_t
      {
        VE,    ///< \f$V_E\f$ Alternator voltage behind commutation
        VC,    ///< \f$V_C\f$ Filtered terminal voltage
        XR,    ///< \f$x_R\f$ PID regulator integral state
        XD,    ///< \f$x_D\f$ PID regulator derivative state
        VR,    ///< \f$VREAL\f$ Amplifier output
        VPID,  ///< \f$V_\mathrm{PID}\f$ PID regulator output
        VFE,   ///< \f$V_\mathrm{FE}\f$ Exciter field-current feedback
        VRECT, ///< \f$V_\mathrm{rect}\f$ Rectifier output voltage
        EFD,   ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External variables of a `Ac8b`.
      enum class Ac8bExternalVariables : size_t
      {
        IFD,  ///< \f$I_\mathrm{fd}\f$ Machine field current
        VREF, ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,   ///< \f$V_S\f$ Stabilizer input signal
        VUEL, ///< \f$V_\mathrm{uel}\f$ Under-excitation limiter input
        VOEL, ///< \f$V_\mathrm{oel}\f$ Over-excitation limiter input
        VREAL,
        VIMAG,
      };

      enum class Ac8bCouplingTerms : size_t
      {
      };

      /**
       * @brief IEEE AC8B alternator-rectifier excitation-system model with a PID voltage regulator.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Ac8b : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Ac8bData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Ac8b, Ac8bData>;

        static constexpr auto VE    = static_cast<size_t>(Ac8bInternalVariables::VE);
        static constexpr auto VC    = static_cast<size_t>(Ac8bInternalVariables::VC);
        static constexpr auto XR    = static_cast<size_t>(Ac8bInternalVariables::XR);
        static constexpr auto XD    = static_cast<size_t>(Ac8bInternalVariables::XD);
        static constexpr auto VR    = static_cast<size_t>(Ac8bInternalVariables::VR);
        static constexpr auto VPID  = static_cast<size_t>(Ac8bInternalVariables::VPID);
        static constexpr auto VFE   = static_cast<size_t>(Ac8bInternalVariables::VFE);
        static constexpr auto VRECT = static_cast<size_t>(Ac8bInternalVariables::VRECT);
        static constexpr auto EFD   = static_cast<size_t>(Ac8bInternalVariables::EFD);

        static constexpr auto IFD   = static_cast<size_t>(Ac8bExternalVariables::IFD);
        static constexpr auto VREF  = static_cast<size_t>(Ac8bExternalVariables::VREF);
        static constexpr auto VS    = static_cast<size_t>(Ac8bExternalVariables::VS);
        static constexpr auto VUEL  = static_cast<size_t>(Ac8bExternalVariables::VUEL);
        static constexpr auto VOEL  = static_cast<size_t>(Ac8bExternalVariables::VOEL);
        static constexpr auto VREAL = static_cast<size_t>(Ac8bExternalVariables::VREAL);
        static constexpr auto VIMAG = static_cast<size_t>(Ac8bExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = AC8B_MANIFEST;

        explicit Ac8b(const ModelDataT& data);
        ~Ac8b() override;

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
        RealT Kpr_{static_cast<RealT>(80.0)};
        RealT Kir_{static_cast<RealT>(5.0)};
        RealT Kdr_{static_cast<RealT>(10.0)};
        RealT Tdr_{static_cast<RealT>(0.1)};
        RealT Vpidmax_{static_cast<RealT>(35.0)};
        RealT Vpidmin_{static_cast<RealT>(-35.0)};
        RealT Ka_{ONE<RealT>};
        RealT Ta_{static_cast<RealT>(0.01)};
        RealT Vrmax_{static_cast<RealT>(35.0)};
        RealT Vrmin_{ZERO<RealT>};
        RealT Kc_{static_cast<RealT>(0.55)};
        RealT Kd_{static_cast<RealT>(1.1)};
        RealT Ke_{ONE<RealT>};
        RealT Te_{static_cast<RealT>(1.2)};
        RealT Vfemax_{static_cast<RealT>(10.0)};
        RealT Vemin_{ZERO<RealT>};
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
