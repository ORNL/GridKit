/**
 * @file Pidgov.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the PIDGOV governor model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/PIDGOV/PidgovData.hpp>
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
      /// Internal variables of a `Pidgov`.
      enum class PidgovInternalVariables : size_t
      {
        XT,    ///< \f$x_T\f$ Penstock state (component base)
        XREG,  ///< \f$x_\mathrm{reg}\f$ Filtered droop signal
        XI,    ///< \f$x_I\f$ Integral controller state
        X1,    ///< \f$x_1\f$ Filtered proportional-integral output
        XD,    ///< \f$x_D\f$ Derivative washout state
        X2,    ///< \f$x_2\f$ Gate demand (component base)
        G,     ///< \f$g\f$ Gate position (component base)
        PGV,   ///< \f$P_\mathrm{GV}\f$ Gate-curve power (component base)
        PMECH, ///< \f$P_\mathrm{m}\f$ Mechanical power (system base)
      };

      /// External signal variables of a `Pidgov`.
      enum class PidgovExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        PELEC, ///< \f$P_\mathrm{e}\f$ Machine electrical power on system base
        PREF,  ///< \f$P^\mathrm{ref}\f$ Active-power reference on system base
        PAUX,  ///< \f$P^\mathrm{aux}\f$ Auxiliary power input on system base
      };

      /**
       * @brief PID hydro turbine-governor model with electrical power or gate position droop.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Pidgov : public Component<scalar_type, index_type>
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
        using Component<scalar_type, index_type>::variable_indices_;
        using Component<scalar_type, index_type>::ws_;
        using Component<scalar_type, index_type>::ws_indices_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = PidgovData<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Pidgov, PidgovData>;

      public:
        explicit Pidgov(const ModelDataT& data);
        ~Pidgov();

        int setGridKitComponentID(IdxT component_id) override final;
        int allocate() override final;
        int initialize() override final;
        int tagDifferentiable() override final;
        int setAbsoluteTolerance(RealT rel_tol) override final;
        int evaluateResidual() override final;
        int evaluateJacobian() override final;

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
        void setDerivedParameters();

        /// Invert the smooth clamp strictly inside its limits.
        RealT inverseClamp(RealT value, RealT lower, RealT upper) const;

        /// Bisect a bracketed nondecreasing residual to machine rounding.
        template <typename FuncT>
        static RealT bisect(RealT a, RealT b, FuncT residual);

        /// Evaluate the gate-to-power curve.
        __attribute__((always_inline)) inline ScalarT gatePower(ScalarT gate) const;

        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();

        IdxT  Feedback_{1};
        RealT Rperm_{static_cast<RealT>(0.05)};
        RealT Treg_{static_cast<RealT>(0.05)};
        RealT Kp_{static_cast<RealT>(2.0)};
        RealT Ki_{static_cast<RealT>(0.4)};
        RealT Kd_{static_cast<RealT>(0.5)};
        RealT Ta_{static_cast<RealT>(0.05)};
        RealT Tb_{static_cast<RealT>(0.4)};
        RealT Dturb_{ZERO<RealT>};
        RealT G0_{static_cast<RealT>(0.1)};
        RealT G1_{static_cast<RealT>(0.4)};
        RealT P1_{static_cast<RealT>(0.4)};
        RealT G2_{static_cast<RealT>(0.8)};
        RealT P2_{static_cast<RealT>(0.9)};
        RealT P3_{ONE<RealT>};
        RealT Gmax_{ONE<RealT>};
        RealT Gmin_{ZERO<RealT>};
        RealT Atw_{ONE<RealT>};
        RealT Tw_{ONE<RealT>};
        RealT Velmax_{static_cast<RealT>(0.1)};
        RealT Velmin_{static_cast<RealT>(-0.1)};

        /// Derived from the parameters and the initial operating point
        RealT gate_on_{ZERO<RealT>};
        RealT Tz_{ZERO<RealT>};

        /// Values of unattached signal inputs
        ScalarT omega_set_{ZERO<RealT>};
        ScalarT pelec_set_{ZERO<RealT>};
        ScalarT pref_set_{ZERO<RealT>};
        ScalarT paux_set_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
