/**
 * @file Ieeeg1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the IEEEG1 governor model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/IEEEG1/Ieeeg1Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Internal variables of a `Ieeeg1`.
      enum class Ieeeg1InternalVariables : size_t
      {
        PGV,     ///< \f$P_\mathrm{GV}\f$ Governor output (component base)
        XLL,     ///< \f$x_\mathrm{LL}\f$ Governor lead-lag state (component base)
        X4,      ///< \f$x_4\f$ Turbine bowl state (component base)
        X5,      ///< \f$x_5\f$ Reheater state (component base)
        X6,      ///< \f$x_6\f$ Crossover state (component base)
        X7,      ///< \f$x_7\f$ Double-reheat state (component base)
        PMECHHP, ///< \f$P_\mathrm{m}^\mathrm{HP}\f$ High-pressure mechanical-power output (system base)
        PMECHLP, ///< \f$P_\mathrm{m}^\mathrm{LP}\f$ Low-pressure mechanical-power output (system base)
      };

      /// External variables of a `Ieeeg1`.
      enum class Ieeeg1ExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        PREF,  ///< \f$P^\mathrm{ref}\f$ Governor reference on system base
        PAUX,  ///< \f$P^\mathrm{aux}\f$ Auxiliary power input on system base
      };

      enum class Ieeeg1CouplingTerms : size_t
      {
      };

      /**
       * @brief IEEE type 1 steam turbine-governor model with two shaft outputs.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Ieeeg1 : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Ieeeg1Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Ieeeg1, Ieeeg1Data>;

        static constexpr auto PGV     = static_cast<size_t>(Ieeeg1InternalVariables::PGV);
        static constexpr auto XLL     = static_cast<size_t>(Ieeeg1InternalVariables::XLL);
        static constexpr auto X4      = static_cast<size_t>(Ieeeg1InternalVariables::X4);
        static constexpr auto X5      = static_cast<size_t>(Ieeeg1InternalVariables::X5);
        static constexpr auto X6      = static_cast<size_t>(Ieeeg1InternalVariables::X6);
        static constexpr auto X7      = static_cast<size_t>(Ieeeg1InternalVariables::X7);
        static constexpr auto PMECHHP = static_cast<size_t>(Ieeeg1InternalVariables::PMECHHP);
        static constexpr auto PMECHLP = static_cast<size_t>(Ieeeg1InternalVariables::PMECHLP);

        static constexpr auto OMEGA = static_cast<size_t>(Ieeeg1ExternalVariables::OMEGA);
        static constexpr auto PREF  = static_cast<size_t>(Ieeeg1ExternalVariables::PREF);
        static constexpr auto PAUX  = static_cast<size_t>(Ieeeg1ExternalVariables::PAUX);

      public:
        static constexpr const auto& manifest = IEEEG1_MANIFEST;

        explicit Ieeeg1(const ModelDataT& data);
        ~Ieeeg1() override;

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

        RealT pmech_hp_{ZERO<RealT>};
        RealT pmech_lp_{ZERO<RealT>};
        RealT speed_{ZERO<RealT>};
        RealT pref_{ZERO<RealT>};
        RealT paux_{ZERO<RealT>};
        RealT K_{static_cast<RealT>(20.0)};
        RealT T1_{ZERO<RealT>};
        RealT T2_{ZERO<RealT>};
        RealT T3_{static_cast<RealT>(0.1)};
        RealT Uo_{static_cast<RealT>(0.1)};
        RealT Uc_{static_cast<RealT>(-0.1)};
        RealT Pmax_{ONE<RealT>};
        RealT Pmin_{ZERO<RealT>};
        RealT T4_{static_cast<RealT>(0.3)};
        RealT K1_{static_cast<RealT>(0.2)};
        RealT K2_{ZERO<RealT>};
        RealT T5_{static_cast<RealT>(5.0)};
        RealT K3_{static_cast<RealT>(0.3)};
        RealT K4_{ZERO<RealT>};
        RealT T6_{static_cast<RealT>(0.5)};
        RealT K5_{static_cast<RealT>(0.5)};
        RealT K6_{ZERO<RealT>};
        RealT T7_{static_cast<RealT>(0.5)};
        RealT K7_{ZERO<RealT>};
        RealT K8_{ZERO<RealT>};
        RealT dbH_{ZERO<RealT>};
        RealT dbL_{ZERO<RealT>};
        RealT db1_{ZERO<RealT>};
        RealT Eps_{ZERO<RealT>};
        RealT db2_{ZERO<RealT>};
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
        RealT khp_{ZERO<RealT>};
        RealT curve_on_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
