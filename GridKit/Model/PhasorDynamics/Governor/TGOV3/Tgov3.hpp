/**
 * @file Tgov3.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the TGOV3 governor model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/TGOV3/Tgov3Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Internal variables of a `Tgov3`.
      enum class Tgov3InternalVariables : size_t
      {
        XLL,   ///< \f$x_\mathrm{LL}\f$ Governor lead-lag state (component base)
        PV,    ///< \f$P_\mathrm{v}\f$ Valve opening (component base)
        P4,    ///< \f$P_4\f$ Steam bowl power (component base)
        PR,    ///< \f$P_\mathrm{R}\f$ Reheater pressure (component base)
        P6,    ///< \f$P_6\f$ Crossover power (component base)
        FLOW,  ///< \f$F_\mathrm{IV}\f$ Intercept valve flow (component base)
        PMECH, ///< \f$P_\mathrm{m}\f$ Mechanical power (system base)
      };

      /// External variables of a `Tgov3`.
      enum class Tgov3ExternalVariables : size_t
      {
        OMEGA,  ///< \f$\omega\f$ Machine speed deviation
        IVALVE, ///< \f$v\f$ Intercept valve position
        PREF,   ///< \f$P^\mathrm{ref}\f$ Active-power reference on system base
        PAUX,   ///< \f$P^\mathrm{aux}\f$ Auxiliary power input on system base
      };

      enum class Tgov3CouplingTerms : size_t
      {
      };

      /**
       * @brief Modified IEEE type 1 steam turbine-governor model with an intercept valve for fast valving.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Tgov3 : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Tgov3Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Tgov3, Tgov3Data>;

        static constexpr auto XLL   = static_cast<size_t>(Tgov3InternalVariables::XLL);
        static constexpr auto PV    = static_cast<size_t>(Tgov3InternalVariables::PV);
        static constexpr auto P4    = static_cast<size_t>(Tgov3InternalVariables::P4);
        static constexpr auto PR    = static_cast<size_t>(Tgov3InternalVariables::PR);
        static constexpr auto P6    = static_cast<size_t>(Tgov3InternalVariables::P6);
        static constexpr auto FLOW  = static_cast<size_t>(Tgov3InternalVariables::FLOW);
        static constexpr auto PMECH = static_cast<size_t>(Tgov3InternalVariables::PMECH);

        static constexpr auto OMEGA  = static_cast<size_t>(Tgov3ExternalVariables::OMEGA);
        static constexpr auto IVALVE = static_cast<size_t>(Tgov3ExternalVariables::IVALVE);
        static constexpr auto PREF   = static_cast<size_t>(Tgov3ExternalVariables::PREF);
        static constexpr auto PAUX   = static_cast<size_t>(Tgov3ExternalVariables::PAUX);

      public:
        static constexpr const auto& manifest = TGOV3_MANIFEST;

        explicit Tgov3(const ModelDataT& data);
        ~Tgov3() override;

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

        /// Evaluate the intercept valve characteristic.
        __attribute__((always_inline)) inline ScalarT valveFlow(ScalarT position) const;

        RealT pmech_{ZERO<RealT>};
        RealT speed_{ZERO<RealT>};
        RealT ivalve_{ONE<RealT>};
        RealT pref_{ZERO<RealT>};
        RealT paux_{ZERO<RealT>};
        RealT K_{static_cast<RealT>(20.0)};
        RealT T1_{static_cast<RealT>(0.2)};
        RealT T2_{ZERO<RealT>};
        RealT T3_{static_cast<RealT>(0.1)};
        RealT Uo_{static_cast<RealT>(0.1)};
        RealT Uc_{static_cast<RealT>(-0.2)};
        RealT Pmax_{ONE<RealT>};
        RealT Pmin_{ZERO<RealT>};
        RealT T4_{static_cast<RealT>(0.3)};
        RealT K1_{static_cast<RealT>(0.3)};
        RealT T5_{static_cast<RealT>(8.0)};
        RealT K2_{static_cast<RealT>(0.4)};
        RealT T6_{static_cast<RealT>(0.4)};
        RealT K3_{static_cast<RealT>(0.3)};
        RealT Prmax_{static_cast<RealT>(1.1)};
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
        RealT dbH_{ZERO<RealT>};
        RealT dbL_{ZERO<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT ktotal_{ZERO<RealT>};
        RealT flow_max_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
