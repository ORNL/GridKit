/**
 * @file Hygov.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the HYGOV governor model.
 */

#pragma once

#include <array>
#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/HYGOV/HygovData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNodeSet.hpp>
#include <GridKit/Model/PhasorDynamics/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    class SignalNode;

    namespace Governor
    {
      /// Internal variables of a `Hygov`.
      enum class HygovInternalVariables : size_t
      {
        XN,      ///< \f$x_n\f$ Speed lead-lag denominator state
        XF,      ///< \f$x_f\f$ Governor error filter output on component base
        C,       ///< \f$c\f$ Desired-gate position on component base
        G,       ///< \f$g\f$ Gate position on component base
        Q,       ///< \f$q\f$ Turbine flow on component base
        OMEGADB, ///< \f$\omega_{\mathrm{db}}\f$ Deadbanded speed deviation
        EF,      ///< \f$e_f\f$ Governor error on component base
        FC,      ///< \f$f_c\f$ Desired-gate derivative target
        RC,      ///< \f$r_c\f$ Rate-limited desired-gate derivative target
        PGV,     ///< \f$P_{\mathrm{GV}}\f$ Gate-to-power curve output on component base
        H,       ///< \f$H\f$ Turbine head on component base
        PMECH,   ///< \f$P_{\mathrm{m}}\f$ Mechanical-power output on system base
      };

      /// External variables of a `Hygov`.
      enum class HygovExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        PREF,  ///< \f$P^{\mathrm{ref}}\f$ Active-power/load reference on system base
        PAUX,  ///< \f$P^{\mathrm{aux}}\f$ Auxiliary power input on system base
      };

      /**
       * @brief Hydro turbine-governor model with temporary droop, gate servo,
       *        and a nonlinear single-penstock turbine.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Hygov : public Component<scalar_type, index_type>
      {
        using Component<scalar_type, index_type>::abs_tol_;
        using Component<scalar_type, index_type>::allocated_;
        using Component<scalar_type, index_type>::alpha_;
        using Component<scalar_type, index_type>::f_;
        using Component<scalar_type, index_type>::gridkit_component_id_;
        using Component<scalar_type, index_type>::J_cols_buffer_;
        using Component<scalar_type, index_type>::J_rows_buffer_;
        using Component<scalar_type, index_type>::J_vals_buffer_;
        using Component<scalar_type, index_type>::nnz_;
        using Component<scalar_type, index_type>::residual_indices_;
        using Component<scalar_type, index_type>::size_;
        using Component<scalar_type, index_type>::tag_;
        using Component<scalar_type, index_type>::va_component_base_;
        using Component<scalar_type, index_type>::va_system_base_;
        using Component<scalar_type, index_type>::variable_indices_;
        using Component<scalar_type, index_type>::wb_;
        using Component<scalar_type, index_type>::ws_;
        using Component<scalar_type, index_type>::ws_indices_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;

      private:
        using ScalarT            = scalar_type;
        using IdxT               = index_type;
        using RealT              = typename Component<ScalarT, IdxT>::RealT;
        using SignalT            = SignalNode<ScalarT, IdxT>;
        using ModelDataT         = HygovData<RealT, IdxT>;
        using SignalNodeSetT     = SignalNodeSet<ScalarT, IdxT>;
        using SignalPortsT       = SignalPorts<ScalarT, ModelDataT>;
        using MonitorT           = Model::VariableMonitor<Hygov, HygovData>;
        using InternalVariablesT = HygovInternalVariables;
        using ExternalVariablesT = HygovExternalVariables;

      public:
        Hygov(const ModelDataT& data);
        ~Hygov();

        int setGridKitComponentID(IdxT component_id) override final;
        int allocate() override final;
        int initialize() override final;
        int tagDifferentiable() override final;
        int setAbsoluteTolerance(RealT rel_tol) override final;
        int evaluateResidual() override final;
        int evaluateJacobian() override final;
        int evaluateAdjointIntegrand() override final;

        std::vector<RealT*> parameters() override final
        {
          return {&Trate_, &Rperm_, &Rtemp_, &Tr_, &Tf_, &Tg_, &Velm_, &Gmax_, &Gmin_, &Tw_, &At_, &Dturb_, &Qnl_, &Tn_, &Tnp_, &db1_, &db2_, &Hdam_, &Gv_[0], &Gv_[1], &Gv_[2], &Gv_[3], &Gv_[4], &Gv_[5], &Pgv_[0], &Pgv_[1], &Pgv_[2], &Pgv_[3], &Pgv_[4], &Pgv_[5]};
        }

        void setDerivedParameters() override final;

        Model::ConfigurationChecks verify() const override final;
        int                        setSignalIndices() override final;

        SignalPortsT& getPorts()
        {
          return ports_;
        }

        const Model::VariableMonitorBase* getMonitor() const override;

        __attribute__((always_inline)) inline int evaluateInternalResidual(
            const ScalarT* y,
            const ScalarT* yp,
            const ScalarT* wb,
            const ScalarT* ws,
            ScalarT*       f);

      private:
        void initializeParameters(const ModelDataT& data);
        void initializeMonitor();

        /// Evaluate the nonlinear gate-to-power curve as a fixed sum of
        /// smooth linear segments.
        __attribute__((always_inline)) inline ScalarT gatePower(ScalarT gate) const;

        /// Steady component-base mechanical power at a gate and dam head.
        RealT initialMechanicalPower(RealT gate, RealT Hdam) const;

        /// Bisect a bracketed initialization residual to machine rounding.
        template <typename FuncT>
        static RealT bisectInitialRoot(RealT a,
                                       RealT b,
                                       RealT fa,
                                       RealT fb,
                                       FuncT residual);

        /// Solve the gate at the configured dam head.
        RealT solveInitialGate(RealT pmech) const;

        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();

        /// Accepted seed distance beyond the achievable-power range edge.
        static constexpr RealT INITIALIZATION_TOLERANCE =
            static_cast<RealT>(100.0) * std::numeric_limits<RealT>::epsilon();

        RealT                Trate_{ZERO<RealT>};
        RealT                Rperm_{static_cast<RealT>(0.04)};
        RealT                Rtemp_{static_cast<RealT>(0.3)};
        RealT                Tr_{static_cast<RealT>(5.0)};
        RealT                Tf_{static_cast<RealT>(0.05)};
        RealT                Tg_{static_cast<RealT>(0.5)};
        RealT                Velm_{static_cast<RealT>(0.2)};
        RealT                Gmax_{ONE<RealT>};
        RealT                Gmin_{ZERO<RealT>};
        RealT                Tw_{ONE<RealT>};
        RealT                At_{static_cast<RealT>(1.2)};
        RealT                Dturb_{static_cast<RealT>(0.5)};
        RealT                Qnl_{static_cast<RealT>(0.05)};
        RealT                Tn_{ZERO<RealT>};
        RealT                Tnp_{ZERO<RealT>};
        RealT                db1_{ZERO<RealT>};
        RealT                db2_{ZERO<RealT>};
        RealT                Hdam_{ONE<RealT>};
        std::array<RealT, 6> Gv_{};
        std::array<RealT, 6> Pgv_{};

        ScalarT pref_set_{0};
        ScalarT paux_set_{0};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
