/**
 * @file H6b.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the H6B governor model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/H6B/H6bData.hpp>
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
      /// Internal variables of a `H6b`.
      enum class H6bInternalVariables : size_t
      {
        XE,    ///< \f$x_\mathrm{e}\f$ Filtered electrical power (component base)
        XW,    ///< \f$x_\omega\f$ Filtered speed deviation
        XI,    ///< \f$x_I\f$ Integral controller state (component base)
        XD,    ///< \f$x_D\f$ Derivative washout state
        V,     ///< \f$v\f$ Gate velocity
        G,     ///< \f$g\f$ Gate position (component base)
        XC,    ///< \f$x_C\f$ Blade cam input
        AB,    ///< \f$a_B\f$ Blade flow factor
        Q,     ///< \f$q\f$ Turbine flow (component base)
        XF,    ///< \f$x_F\f$ Pre-positioning signal (component base)
        UPI,   ///< \f$u_\mathrm{PI}\f$ Limited proportional-integral output (component base)
        GC,    ///< \f$g_C\f$ Gate command (component base)
        BC,    ///< \f$b_C\f$ Blade factor demand
        AF,    ///< \f$a_F\f$ Turbine flow area (component base)
        HEAD,  ///< \f$H\f$ Turbine head (component base)
        PMECH, ///< \f$P_\mathrm{m}\f$ Mechanical power (system base)
      };

      /// External signal variables of a `H6b`.
      enum class H6bExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        FREQ,  ///< \f$f\f$ Bus frequency
        PELEC, ///< \f$P_\mathrm{e}\f$ Machine electrical power on system base
        PREF,  ///< \f$P^\mathrm{ref}\f$ Active-power reference on system base
      };

      /**
       * @brief Hydro turbine-governor model with a PID controller, power pre-positioning, and Kaplan blade control.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class H6b : public Component<scalar_type, index_type>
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
        using ModelDataT   = H6bData<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<H6b, H6bData>;

      public:
        explicit H6b(const ModelDataT& data);
        ~H6b();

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

        /// Apply the blade servo deadband in percent of stroke.
        static __attribute__((always_inline)) inline ScalarT strokeDeadband(ScalarT error, RealT width);

        /// Evaluate the gate flow area curve.
        __attribute__((always_inline)) inline ScalarT gateArea(ScalarT gate) const;

        /// Evaluate the blade cam curve.
        __attribute__((always_inline)) inline ScalarT bladeFactor(ScalarT gate) const;

        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();

        IdxT  Fd_{0};
        RealT Tsp_{static_cast<RealT>(0.05)};
        RealT Tpe_{static_cast<RealT>(0.05)};
        RealT Re_{ZERO<RealT>};
        RealT Rg_{static_cast<RealT>(0.05)};
        RealT Kp_{static_cast<RealT>(1.8)};
        RealT Ki_{static_cast<RealT>(0.25)};
        RealT Kd_{static_cast<RealT>(0.3)};
        RealT Td_{static_cast<RealT>(0.05)};
        RealT Ttp_{ZERO<RealT>};
        RealT Kfp_{ZERO<RealT>};
        RealT Tff_{ONE<RealT>};
        RealT Vtp_{static_cast<RealT>(0.1)};
        RealT Gmax_{ONE<RealT>};
        RealT Gmin_{ZERO<RealT>};
        RealT Kg_{static_cast<RealT>(2.0)};
        RealT Tg_{static_cast<RealT>(0.05)};
        RealT Velm_{static_cast<RealT>(0.2)};
        RealT Gatebl_{ZERO<RealT>};
        RealT Dturb_{static_cast<RealT>(0.5)};
        RealT Dbbld_{ZERO<RealT>};
        RealT Tbf_{static_cast<RealT>(0.5)};
        RealT Blbld_{ZERO<RealT>};
        RealT Tbs_{static_cast<RealT>(2.0)};
        RealT Tw_{ONE<RealT>};
        RealT Hdam_{ONE<RealT>};
        RealT Deff_{static_cast<RealT>(0.5)};
        RealT Pnl_{static_cast<RealT>(0.08)};
        RealT Gv0_{ZERO<RealT>};
        RealT Gv1_{ZERO<RealT>};
        RealT Gv2_{ZERO<RealT>};
        RealT Gv3_{ZERO<RealT>};
        RealT Gv4_{ZERO<RealT>};
        RealT Gv5_{ZERO<RealT>};
        RealT Gv6_{ZERO<RealT>};
        RealT Gv7_{ZERO<RealT>};
        RealT Gv8_{ZERO<RealT>};
        RealT Gv9_{ZERO<RealT>};
        RealT Agv0_{ZERO<RealT>};
        RealT Agv1_{ZERO<RealT>};
        RealT Agv2_{ZERO<RealT>};
        RealT Agv3_{ZERO<RealT>};
        RealT Agv4_{ZERO<RealT>};
        RealT Agv5_{ZERO<RealT>};
        RealT Agv6_{ZERO<RealT>};
        RealT Agv7_{ZERO<RealT>};
        RealT Agv8_{ZERO<RealT>};
        RealT Agv9_{ZERO<RealT>};
        RealT Bgv0_{ZERO<RealT>};
        RealT Bgv1_{ZERO<RealT>};
        RealT Bgv2_{ZERO<RealT>};
        RealT Bgv3_{ZERO<RealT>};
        RealT Bgv4_{ZERO<RealT>};
        RealT Bgv5_{ZERO<RealT>};
        RealT Bgv6_{ZERO<RealT>};
        RealT Bgv7_{ZERO<RealT>};
        RealT Bgv8_{ZERO<RealT>};
        RealT Bgv9_{ZERO<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT freq_on_{ZERO<RealT>};
        RealT error_on_{ZERO<RealT>};
        RealT curves_{ZERO<RealT>};
        RealT pref_{ZERO<RealT>};

        /// Values of unattached signal inputs
        ScalarT omega_set_{ZERO<RealT>};
        ScalarT freq_set_{ONE<RealT>};
        ScalarT pelec_set_{ZERO<RealT>};
        ScalarT pref_set_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
