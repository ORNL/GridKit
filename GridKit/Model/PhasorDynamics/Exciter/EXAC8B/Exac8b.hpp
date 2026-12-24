/**
 * @file Exac8b.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the EXAC8B exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXAC8B/Exac8bData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Exac8b`.
      enum class Exac8bInternalVariables : size_t
      {
        VE,    ///< \f$V_E\f$ Alternator voltage behind commutation
        VC,    ///< \f$V_C\f$ Filtered terminal voltage
        VR,    ///< \f$VREAL\f$ Voltage-regulator output
        XD,    ///< \f$x_D\f$ Derivative state
        XI,    ///< \f$x_I\f$ Integral state
        VFE,   ///< \f$V_\mathrm{FE}\f$ Exciter field-current feedback
        VRECT, ///< \f$V_\mathrm{rect}\f$ Rectifier output voltage
        EFD,   ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External variables of a `Exac8b`.
      enum class Exac8bExternalVariables : size_t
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

      enum class Exac8bCouplingTerms : size_t
      {
      };

      /**
       * @brief Brushless alternator-rectifier excitation-system model with a PID voltage regulator.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Exac8b : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Exac8bData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Exac8b, Exac8bData>;

        static constexpr auto VE    = static_cast<size_t>(Exac8bInternalVariables::VE);
        static constexpr auto VC    = static_cast<size_t>(Exac8bInternalVariables::VC);
        static constexpr auto VR    = static_cast<size_t>(Exac8bInternalVariables::VR);
        static constexpr auto XD    = static_cast<size_t>(Exac8bInternalVariables::XD);
        static constexpr auto XI    = static_cast<size_t>(Exac8bInternalVariables::XI);
        static constexpr auto VFE   = static_cast<size_t>(Exac8bInternalVariables::VFE);
        static constexpr auto VRECT = static_cast<size_t>(Exac8bInternalVariables::VRECT);
        static constexpr auto EFD   = static_cast<size_t>(Exac8bInternalVariables::EFD);

        static constexpr auto OMEGA = static_cast<size_t>(Exac8bExternalVariables::OMEGA);
        static constexpr auto IFD   = static_cast<size_t>(Exac8bExternalVariables::IFD);
        static constexpr auto VREF  = static_cast<size_t>(Exac8bExternalVariables::VREF);
        static constexpr auto VS    = static_cast<size_t>(Exac8bExternalVariables::VS);
        static constexpr auto VUEL  = static_cast<size_t>(Exac8bExternalVariables::VUEL);
        static constexpr auto VOEL  = static_cast<size_t>(Exac8bExternalVariables::VOEL);
        static constexpr auto VREAL = static_cast<size_t>(Exac8bExternalVariables::VREAL);
        static constexpr auto VIMAG = static_cast<size_t>(Exac8bExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = EXAC8B_MANIFEST;

        explicit Exac8b(const ModelDataT& data);
        ~Exac8b() override;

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
        RealT Kvp_{static_cast<RealT>(80.0)};
        RealT Kvi_{static_cast<RealT>(5.0)};
        RealT Kvd_{static_cast<RealT>(10.0)};
        RealT Tvd_{static_cast<RealT>(0.1)};
        RealT ViMax_{static_cast<RealT>(0.2)};
        RealT Ta_{static_cast<RealT>(0.01)};
        RealT Vrmax_{static_cast<RealT>(35.0)};
        RealT Vrmin_{ZERO<RealT>};
        RealT Ke_{ONE<RealT>};
        RealT Te_{static_cast<RealT>(1.2)};
        RealT Kc_{static_cast<RealT>(0.55)};
        RealT Kd_{static_cast<RealT>(1.1)};
        RealT E1_{static_cast<RealT>(6.5)};
        RealT SE1_{static_cast<RealT>(0.3)};
        RealT E2_{static_cast<RealT>(9.0)};
        RealT SE2_{static_cast<RealT>(3.0)};
        IdxT  Limflg_{0};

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
