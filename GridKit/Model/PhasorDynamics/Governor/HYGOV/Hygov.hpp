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
      class Hygov final : public Component<scalar_type, index_type>
      {
        using Component<scalar_type, index_type>::abs_tol_;
        using Component<scalar_type, index_type>::allocated_;
        using Component<scalar_type, index_type>::f_;
        using Component<scalar_type, index_type>::gridkit_component_id_;
        using Component<scalar_type, index_type>::residual_indices_;
        using Component<scalar_type, index_type>::size_;
        using Component<scalar_type, index_type>::tag_;
        using Component<scalar_type, index_type>::va_system_base_;
        using Component<scalar_type, index_type>::variable_indices_;
        using Component<scalar_type, index_type>::p_;
        using Component<scalar_type, index_type>::ws_;
        using Component<scalar_type, index_type>::ws_indices_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;

      public:
        using ComponentT         = Component<scalar_type, index_type>;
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
        using DerivedParametersT = Utilities::EmptyEnum;

        Hygov(const ModelDataT& data);
        ~Hygov();

        int setGridKitComponentID(IdxT component_id) override final;
        int allocate() override final;
        int initialize() override final;
        int tagDifferentiable() override final;
        int setAbsoluteTolerance(RealT rel_tol) override final;
        int evaluateResidual() override final;
        int evaluateJacobian() override final;
        int evaluateParameterJacobian() override final;
        int evaluateHessian() override final;

        __attribute__((always_inline)) inline void setDerivedParameters(ScalarT* p) const override final;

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
            const ScalarT* p,
            ScalarT*       f) const override final;

      private:
        void initializeParameters(const ModelDataT& data);
        void initializeMonitor();

        /// Evaluate the nonlinear gate-to-power curve as a fixed sum of
        /// smooth linear segments.
        __attribute__((always_inline)) inline ScalarT gatePower(ScalarT gate, const ScalarT* p) const;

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

        /// Points of the gate-to-power curve
        static constexpr size_t NUM_CURVE_POINTS = 6;

        /// Accepted seed distance beyond the achievable-power range edge.
        static constexpr RealT INITIALIZATION_TOLERANCE =
            static_cast<RealT>(100.0) * std::numeric_limits<RealT>::epsilon();

        ScalarT pref_set_{0};
        ScalarT paux_set_{0};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
