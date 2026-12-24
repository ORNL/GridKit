/**
 * @file Pf2.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the PF2 power factor controller model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/PF2/Pf2Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Internal variables of a `Pf2`.
      enum class Pf2InternalVariables : size_t
      {
        XI,   ///< \f$x_I\f$ Integral state
        PT,   ///< \f$P_T\f$ Machine active power (component base)
        QT,   ///< \f$Q_T\f$ Machine reactive power (component base)
        VREF, ///< \f$V_\mathrm{ref}\f$ Exciter voltage reference
      };

      /// External variables of a `Pf2`.
      enum class Pf2ExternalVariables : size_t
      {
        IR,    ///< \f$I_r\f$ Machine terminal current, real component on system base
        II,    ///< \f$I_i\f$ Machine terminal current, imaginary component on system base
        VUEL,  ///< \f$V_\mathrm{uel}\f$ Under-excitation limiter output
        VOEL,  ///< \f$V_\mathrm{oel}\f$ Over-excitation limiter output
        VSCL,  ///< \f$V_\mathrm{scl}\f$ Stator current limiter output
        PFREF, ///< \f$\mathrm{PF}^\mathrm{ref}\f$ Normalized power factor reference
        VR,
        VI,
      };

      enum class Pf2CouplingTerms : size_t
      {
      };

      /**
       * @brief IEEE type 2 power factor controller model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Pf2 : public Component<scalar_type, index_type>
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
        using Component<scalar_type, index_type>::va_component_base_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = typename Pf2Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Pf2, Pf2Data>;

        static constexpr auto XI   = static_cast<size_t>(Pf2InternalVariables::XI);
        static constexpr auto PT   = static_cast<size_t>(Pf2InternalVariables::PT);
        static constexpr auto QT   = static_cast<size_t>(Pf2InternalVariables::QT);
        static constexpr auto VREF = static_cast<size_t>(Pf2InternalVariables::VREF);

        static constexpr auto IR    = static_cast<size_t>(Pf2ExternalVariables::IR);
        static constexpr auto II    = static_cast<size_t>(Pf2ExternalVariables::II);
        static constexpr auto VUEL  = static_cast<size_t>(Pf2ExternalVariables::VUEL);
        static constexpr auto VOEL  = static_cast<size_t>(Pf2ExternalVariables::VOEL);
        static constexpr auto VSCL  = static_cast<size_t>(Pf2ExternalVariables::VSCL);
        static constexpr auto PFREF = static_cast<size_t>(Pf2ExternalVariables::PFREF);
        static constexpr auto VR    = static_cast<size_t>(Pf2ExternalVariables::VR);
        static constexpr auto VI    = static_cast<size_t>(Pf2ExternalVariables::VI);

      public:
        static constexpr const auto& manifest = PF2_MANIFEST;

        explicit Pf2(const ModelDataT& data);
        ~Pf2() override;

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

        RealT vref_{ZERO<RealT>};
        RealT ir_{ZERO<RealT>};
        RealT ii_{ZERO<RealT>};
        RealT vuel_{ZERO<RealT>};
        RealT voel_{ZERO<RealT>};
        RealT vscl_{ZERO<RealT>};
        RealT pfref_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT VITmin_{static_cast<RealT>(0.1)};
        RealT VVTmin_{static_cast<RealT>(0.95)};
        RealT VVTmax_{static_cast<RealT>(1.05)};
        RealT KPpf_{static_cast<RealT>(0.1)};
        RealT KIpf_{static_cast<RealT>(0.2)};
        RealT VPFLMT_{static_cast<RealT>(0.1)};

        /// Derived from the parameters and the initial operating point
        RealT it_on_{ZERO<RealT>};
        RealT GI_{ZERO<RealT>};
        RealT EPSLIM_{ZERO<RealT>};
        RealT Smin_{ZERO<RealT>};
        RealT Vua_{ZERO<RealT>};
        RealT Voa_{ZERO<RealT>};
        RealT Vsi_{ZERO<RealT>};
        RealT Vrefi_{ZERO<RealT>};
        RealT vuel_on_{ZERO<RealT>};
        RealT voel_on_{ZERO<RealT>};
        RealT vscl_on_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
