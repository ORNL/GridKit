/**
 * @file Wsieg1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the WSIEG1 governor model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WSIEG1/Wsieg1Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Internal variables of a `Wsieg1`.
      enum class Wsieg1InternalVariables : size_t
      {
        XLL,     ///< \f$x_\mathrm{LL}\f$ Governor lead-lag state (component base)
        PV,      ///< \f$P_\mathrm{v}\f$ Valve opening (component base)
        P4,      ///< \f$P_4\f$ Steam bowl power (component base)
        P5,      ///< \f$P_5\f$ Reheater power (component base)
        P6,      ///< \f$P_6\f$ Crossover power (component base)
        P7,      ///< \f$P_7\f$ Double-reheat power (component base)
        PMECH,   ///< \f$P_\mathrm{m}^\mathrm{HP}\f$ High-pressure mechanical power (system base)
        PMECHLP, ///< \f$P_\mathrm{m}^\mathrm{LP}\f$ Low-pressure mechanical power (system base)
      };

      /// External variables of a `Wsieg1`.
      enum class Wsieg1ExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        PREF,  ///< \f$P^\mathrm{ref}\f$ Active-power reference on system base
        PAUX,  ///< \f$P^\mathrm{aux}\f$ Auxiliary power input on system base
      };

      enum class Wsieg1CouplingTerms : size_t
      {
      };

      /**
       * @brief WECC modified IEEE type 1 steam turbine-governor model with two shaft outputs.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Wsieg1 : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Wsieg1Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Wsieg1, Wsieg1Data>;

        static constexpr auto XLL     = static_cast<size_t>(Wsieg1InternalVariables::XLL);
        static constexpr auto PV      = static_cast<size_t>(Wsieg1InternalVariables::PV);
        static constexpr auto P4      = static_cast<size_t>(Wsieg1InternalVariables::P4);
        static constexpr auto P5      = static_cast<size_t>(Wsieg1InternalVariables::P5);
        static constexpr auto P6      = static_cast<size_t>(Wsieg1InternalVariables::P6);
        static constexpr auto P7      = static_cast<size_t>(Wsieg1InternalVariables::P7);
        static constexpr auto PMECH   = static_cast<size_t>(Wsieg1InternalVariables::PMECH);
        static constexpr auto PMECHLP = static_cast<size_t>(Wsieg1InternalVariables::PMECHLP);

        static constexpr auto OMEGA = static_cast<size_t>(Wsieg1ExternalVariables::OMEGA);
        static constexpr auto PREF  = static_cast<size_t>(Wsieg1ExternalVariables::PREF);
        static constexpr auto PAUX  = static_cast<size_t>(Wsieg1ExternalVariables::PAUX);

      public:
        static constexpr const auto& manifest = WSIEG1_MANIFEST;

        explicit Wsieg1(const ModelDataT& data);
        ~Wsieg1() override;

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
        RealT pmechlp_{ZERO<RealT>};
        RealT speed_{ZERO<RealT>};
        RealT pref_{ZERO<RealT>};
        RealT paux_{ZERO<RealT>};
        RealT K_{static_cast<RealT>(20.0)};
        RealT T1_{ZERO<RealT>};
        RealT T2_{ZERO<RealT>};
        RealT T3_{static_cast<RealT>(0.1)};
        RealT Uo_{static_cast<RealT>(0.1)};
        RealT Uc_{static_cast<RealT>(-0.2)};
        RealT Pmax_{ONE<RealT>};
        RealT Pmin_{ZERO<RealT>};
        RealT T4_{static_cast<RealT>(0.3)};
        RealT K1_{static_cast<RealT>(0.3)};
        RealT K2_{ZERO<RealT>};
        RealT T5_{static_cast<RealT>(5.0)};
        RealT K3_{static_cast<RealT>(0.4)};
        RealT K4_{ZERO<RealT>};
        RealT T6_{static_cast<RealT>(0.5)};
        RealT K5_{static_cast<RealT>(0.3)};
        RealT K6_{ZERO<RealT>};
        RealT T7_{ZERO<RealT>};
        RealT K7_{ZERO<RealT>};
        RealT K8_{ZERO<RealT>};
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
        IdxT  Iblock_{0};

        /// Derived from the parameters and the initial operating point
        RealT khp_{ZERO<RealT>};
        RealT curve_on_{ZERO<RealT>};
        RealT pvmin_{ZERO<RealT>};
        RealT pvmax_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
