/**
 * @file Gastge.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the GASTGE governor model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/GASTGE/GastgeData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Internal variables of a `Gastge`.
      enum class GastgeInternalVariables : size_t
      {
        XLL,   ///< \f$x_\mathrm{LL}\f$ Governor lead-lag state (component base)
        VALVE, ///< \f$V\f$ Valve position (component base)
        XT,    ///< \f$x_\mathrm{T}\f$ Turbine lead-lag state (component base)
        TEX,   ///< \f$T_\mathrm{ex}\f$ Exhaust temperature (component base)
        VAVG,  ///< \f$V^\mathrm{avg}\f$ Averaged valve position (component base)
        PMECH, ///< \f$P_\mathrm{m}\f$ Mechanical power (system base)
      };

      /// External variables of a `Gastge`.
      enum class GastgeExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        PREF,  ///< \f$P^\mathrm{ref}\f$ Active-power reference on system base
        PAUX,  ///< \f$P^\mathrm{aux}\f$ Auxiliary power input on system base
      };

      enum class GastgeCouplingTerms : size_t
      {
      };

      /**
       * @brief Gas turbine-governor model with a temperature load limit and a two-level valve rate limit.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Gastge : public Component<scalar_type, index_type>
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
        using Component<scalar_type, index_type>::freq_system_base_;
        using Component<scalar_type, index_type>::va_component_base_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = typename GastgeData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Gastge, GastgeData>;

        static constexpr auto XLL   = static_cast<size_t>(GastgeInternalVariables::XLL);
        static constexpr auto VALVE = static_cast<size_t>(GastgeInternalVariables::VALVE);
        static constexpr auto XT    = static_cast<size_t>(GastgeInternalVariables::XT);
        static constexpr auto TEX   = static_cast<size_t>(GastgeInternalVariables::TEX);
        static constexpr auto VAVG  = static_cast<size_t>(GastgeInternalVariables::VAVG);
        static constexpr auto PMECH = static_cast<size_t>(GastgeInternalVariables::PMECH);

        static constexpr auto OMEGA = static_cast<size_t>(GastgeExternalVariables::OMEGA);
        static constexpr auto PREF  = static_cast<size_t>(GastgeExternalVariables::PREF);
        static constexpr auto PAUX  = static_cast<size_t>(GastgeExternalVariables::PAUX);

      public:
        static constexpr const auto& manifest = GASTGE_MANIFEST;

        explicit Gastge(const ModelDataT& data);
        ~Gastge() override;

        int  allocate() override final;
        int  initialize() override final;
        int  tagDifferentiable() override final;
        int  setIndices() override final;
        void gather() override final;
        int  evaluateResidual() override final;
        int  evaluateJacobian() override final;

        Model::ConfigurationChecks verify() const override final;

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

        /// Evaluate the nonlinear gain curve.
        __attribute__((always_inline)) inline ScalarT gatePower(ScalarT gate) const;

        RealT pmech_{ZERO<RealT>};
        RealT speed_{ZERO<RealT>};
        RealT pref_{ZERO<RealT>};
        RealT paux_{ZERO<RealT>};
        RealT R_{static_cast<RealT>(0.05)};
        RealT T1_{static_cast<RealT>(0.4)};
        RealT T2_{static_cast<RealT>(0.1)};
        RealT T3_{static_cast<RealT>(3.0)};
        RealT Lmax_{ONE<RealT>};
        RealT Kt_{static_cast<RealT>(3.0)};
        RealT Vmax_{ONE<RealT>};
        RealT Vmin_{static_cast<RealT>(-0.05)};
        RealT Dturb_{ZERO<RealT>};
        RealT Fidle_{ZERO<RealT>};
        RealT Rmax_{ONE<RealT>};
        RealT Linc_{static_cast<RealT>(0.05)};
        RealT Tltr_{static_cast<RealT>(10.0)};
        RealT Ltrat_{static_cast<RealT>(0.02)};
        RealT A_{ZERO<RealT>};
        RealT B_{ONE<RealT>};
        RealT db1pu_{ZERO<RealT>};
        RealT Err_{ZERO<RealT>};
        RealT db2pu_{ZERO<RealT>};
        RealT Gv1_{ZERO<RealT>};
        RealT Pgv1_{ZERO<RealT>};
        RealT Gv2_{ZERO<RealT>};
        RealT Pgv2_{ZERO<RealT>};
        RealT Gv3_{ZERO<RealT>};
        RealT Pgv3_{ZERO<RealT>};
        RealT Gv4_{ZERO<RealT>};
        RealT Pgv4_{ZERO<RealT>};
        RealT Gv5_{ZERO<RealT>};
        RealT Pgv5_{ZERO<RealT>};
        RealT Gv6_{ZERO<RealT>};
        RealT Pgv6_{ZERO<RealT>};
        RealT Ka_{ONE<RealT>};
        RealT T4_{ZERO<RealT>};
        RealT T5_{ZERO<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT curve_on_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
