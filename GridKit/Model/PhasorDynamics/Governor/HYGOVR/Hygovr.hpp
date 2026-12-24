/**
 * @file Hygovr.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the HYGOVR governor model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/HYGOVR/HygovrData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Internal variables of a `Hygovr`.
      enum class HygovrInternalVariables : size_t
      {
        X1,    ///< \f$x_1\f$ Input filter state
        X2,    ///< \f$x_2\f$ First lead-lag state
        X3,    ///< \f$x_3\f$ Second lead-lag state
        X4,    ///< \f$x_4\f$ Third lead-lag state
        X5,    ///< \f$x_5\f$ Fourth lead-lag state
        C,     ///< \f$c\f$ Governor output (component base)
        V,     ///< \f$v\f$ Gate velocity
        G,     ///< \f$g\f$ Gate position (component base)
        Q,     ///< \f$q\f$ Turbine flow (component base)
        XE,    ///< \f$x_\mathrm{e}\f$ Filtered electrical power (component base)
        PGV,   ///< \f$P_\mathrm{GV}\f$ Gate-curve power (component base)
        HEAD,  ///< \f$H\f$ Turbine head (component base)
        PMECH, ///< \f$P_\mathrm{m}\f$ Mechanical power (system base)
      };

      /// External variables of a `Hygovr`.
      enum class HygovrExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        PELEC, ///< \f$P_\mathrm{e}\f$ Machine electrical power on system base
        PREF,  ///< \f$P^\mathrm{ref}\f$ Active-power reference on system base
        PAUX,  ///< \f$P^\mathrm{aux}\f$ Auxiliary power input on system base
      };

      enum class HygovrCouplingTerms : size_t
      {
      };

      /**
       * @brief Fourth-order lead-lag hydro turbine-governor model with a nonlinear penstock.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Hygovr : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename HygovrData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Hygovr, HygovrData>;

        static constexpr auto X1    = static_cast<size_t>(HygovrInternalVariables::X1);
        static constexpr auto X2    = static_cast<size_t>(HygovrInternalVariables::X2);
        static constexpr auto X3    = static_cast<size_t>(HygovrInternalVariables::X3);
        static constexpr auto X4    = static_cast<size_t>(HygovrInternalVariables::X4);
        static constexpr auto X5    = static_cast<size_t>(HygovrInternalVariables::X5);
        static constexpr auto C     = static_cast<size_t>(HygovrInternalVariables::C);
        static constexpr auto V     = static_cast<size_t>(HygovrInternalVariables::V);
        static constexpr auto G     = static_cast<size_t>(HygovrInternalVariables::G);
        static constexpr auto Q     = static_cast<size_t>(HygovrInternalVariables::Q);
        static constexpr auto XE    = static_cast<size_t>(HygovrInternalVariables::XE);
        static constexpr auto PGV   = static_cast<size_t>(HygovrInternalVariables::PGV);
        static constexpr auto HEAD  = static_cast<size_t>(HygovrInternalVariables::HEAD);
        static constexpr auto PMECH = static_cast<size_t>(HygovrInternalVariables::PMECH);

        static constexpr auto OMEGA = static_cast<size_t>(HygovrExternalVariables::OMEGA);
        static constexpr auto PELEC = static_cast<size_t>(HygovrExternalVariables::PELEC);
        static constexpr auto PREF  = static_cast<size_t>(HygovrExternalVariables::PREF);
        static constexpr auto PAUX  = static_cast<size_t>(HygovrExternalVariables::PAUX);

      public:
        static constexpr const auto& manifest = HYGOVR_MANIFEST;

        explicit Hygovr(const ModelDataT& data);
        ~Hygovr() override;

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

        /// Evaluate the gate-to-power curve.
        __attribute__((always_inline)) inline ScalarT gatePower(ScalarT gate) const;

        RealT pmech_{ZERO<RealT>};
        RealT gate_{ZERO<RealT>};
        RealT speed_{ZERO<RealT>};
        RealT pelec_{ZERO<RealT>};
        RealT pref_{ZERO<RealT>};
        RealT paux_{ZERO<RealT>};
        RealT Pmax_{ONE<RealT>};
        RealT Pmin_{ZERO<RealT>};
        RealT R_{static_cast<RealT>(0.05)};
        RealT Td_{static_cast<RealT>(0.05)};
        RealT T1_{static_cast<RealT>(1.5)};
        RealT T2_{static_cast<RealT>(0.1)};
        RealT T3_{static_cast<RealT>(1.5)};
        RealT T4_{static_cast<RealT>(0.1)};
        RealT T5_{ZERO<RealT>};
        RealT T6_{static_cast<RealT>(0.05)};
        RealT T7_{ZERO<RealT>};
        RealT T8_{static_cast<RealT>(0.05)};
        RealT Tp_{static_cast<RealT>(0.05)};
        RealT Velopen_{static_cast<RealT>(0.2)};
        RealT Velclose_{static_cast<RealT>(-0.2)};
        RealT Ki_{static_cast<RealT>(0.5)};
        RealT Kg_{static_cast<RealT>(2.0)};
        RealT Gmax_{static_cast<RealT>(1.05)};
        RealT Gmin_{static_cast<RealT>(-0.05)};
        RealT Tt_{ZERO<RealT>};
        RealT db1_{ZERO<RealT>};
        RealT Eps_{ZERO<RealT>};
        RealT db2_{ZERO<RealT>};
        RealT Tw_{ONE<RealT>};
        RealT At_{static_cast<RealT>(1.2)};
        RealT Dturb_{static_cast<RealT>(0.2)};
        RealT Qnl_{static_cast<RealT>(0.08)};
        RealT H0_{ONE<RealT>};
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

        /// Derived from the parameters and the initial operating point
        RealT pelec_on_{ZERO<RealT>};
        RealT curve_on_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
