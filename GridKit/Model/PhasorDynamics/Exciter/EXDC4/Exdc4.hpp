/**
 * @file Exdc4.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the EXDC4 exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXDC4/Exdc4Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Exdc4`.
      enum class Exdc4InternalVariables : size_t
      {
        EFDP, ///< \f$E_\mathrm{fd}'\f$ Exciter field voltage
        VC,   ///< \f$V_C\f$ Filtered terminal voltage
        VRH,  ///< \f$V_\mathrm{RH}\f$ Rheostat setting
        EV,   ///< \f$e_V\f$ Voltage error
        VR,   ///< \f$VREAL\f$ Regulator output
        EFD,  ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External variables of a `Exdc4`.
      enum class Exdc4ExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        VREF,  ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,    ///< \f$V_S\f$ Stabilizer input signal
        VUEL,  ///< \f$V_\mathrm{uel}\f$ Under-excitation limiter input
        VOEL,  ///< \f$V_\mathrm{oel}\f$ Over-excitation limiter input
        VREAL,
        VIMAG,
      };

      enum class Exdc4CouplingTerms : size_t
      {
      };

      /**
       * @brief PSLF form of the IEEE type 4 excitation-system model with a noncontinuous regulator.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Exdc4 : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Exdc4Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Exdc4, Exdc4Data>;

        static constexpr auto EFDP = static_cast<size_t>(Exdc4InternalVariables::EFDP);
        static constexpr auto VC   = static_cast<size_t>(Exdc4InternalVariables::VC);
        static constexpr auto VRH  = static_cast<size_t>(Exdc4InternalVariables::VRH);
        static constexpr auto EV   = static_cast<size_t>(Exdc4InternalVariables::EV);
        static constexpr auto VR   = static_cast<size_t>(Exdc4InternalVariables::VR);
        static constexpr auto EFD  = static_cast<size_t>(Exdc4InternalVariables::EFD);

        static constexpr auto OMEGA = static_cast<size_t>(Exdc4ExternalVariables::OMEGA);
        static constexpr auto VREF  = static_cast<size_t>(Exdc4ExternalVariables::VREF);
        static constexpr auto VS    = static_cast<size_t>(Exdc4ExternalVariables::VS);
        static constexpr auto VUEL  = static_cast<size_t>(Exdc4ExternalVariables::VUEL);
        static constexpr auto VOEL  = static_cast<size_t>(Exdc4ExternalVariables::VOEL);
        static constexpr auto VREAL = static_cast<size_t>(Exdc4ExternalVariables::VREAL);
        static constexpr auto VIMAG = static_cast<size_t>(Exdc4ExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = EXDC4_MANIFEST;

        explicit Exdc4(const ModelDataT& data);
        ~Exdc4() override;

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
        RealT Kr_{static_cast<RealT>(0.02)};
        RealT Trh_{static_cast<RealT>(20.0)};
        RealT Kv_{static_cast<RealT>(0.05)};
        RealT Vrmax_{static_cast<RealT>(5.0)};
        RealT Vrmin_{ZERO<RealT>};
        RealT Te_{static_cast<RealT>(0.5)};
        RealT Ke_{ONE<RealT>};
        RealT E1_{static_cast<RealT>(3.375)};
        RealT SE1_{static_cast<RealT>(0.267)};
        RealT E2_{static_cast<RealT>(3.15)};
        RealT SE2_{static_cast<RealT>(0.068)};

        /// Derived from the parameters and the initial operating point
        RealT SA_{ZERO<RealT>};
        RealT SB_{ZERO<RealT>};
        RealT kr_on_{ZERO<RealT>};
        RealT vuel_on_{ZERO<RealT>};
        RealT voel_on_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
