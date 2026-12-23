/**
 * @file Wehgov.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the WEHGOV governor model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WEHGOV/WehgovData.hpp>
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
      /// Internal variables of a `Wehgov`.
      enum class WehgovInternalVariables : size_t
      {
        XPV,   ///< \f$x_\mathrm{PV}\f$ Pilot valve position (component base)
        V,     ///< \f$v\f$ Gate velocity
        G,     ///< \f$g\f$ Gate position (component base)
        Q,     ///< \f$q\f$ Turbine flow (component base)
        XD,    ///< \f$x_D\f$ Derivative washout state
        XI,    ///< \f$x_I\f$ Integral controller state (component base)
        XE,    ///< \f$x_\mathrm{e}\f$ Filtered electrical power (component base)
        U,     ///< \f$u\f$ Governor output (component base)
        QSS,   ///< \f$q_\mathrm{ss}\f$ Steady-state flow at rated head (component base)
        HEAD,  ///< \f$H\f$ Turbine head (component base)
        PMSS,  ///< \f$P_\mathrm{mss}\f$ Steady-state power at rated head (component base)
        PMECH, ///< \f$P_\mathrm{m}\f$ Mechanical power (system base)
      };

      /// External signal variables of a `Wehgov`.
      enum class WehgovExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        PELEC, ///< \f$P_\mathrm{e}\f$ Machine electrical power on system base
        PREF,  ///< \f$P^\mathrm{ref}\f$ Active-power reference on system base
        PAUX,  ///< \f$P^\mathrm{aux}\f$ Auxiliary power input on system base
      };

      /**
       * @brief Woodward electric hydro governor model with a PID controller and a nonlinear penstock.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Wehgov : public Component<scalar_type, index_type>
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
        using Component<scalar_type, index_type>::freq_system_base_;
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
        using ModelDataT   = WehgovData<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Wehgov, WehgovData>;

      public:
        explicit Wehgov(const ModelDataT& data);
        ~Wehgov();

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

        /// Evaluate the gate-to-flow curve.
        __attribute__((always_inline)) inline ScalarT gateFlow(ScalarT gate) const;

        /// Evaluate the flow-to-power curve.
        __attribute__((always_inline)) inline ScalarT flowPower(ScalarT flow) const;

        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();

        IdxT  Feedback_{1};
        RealT RpermGate_{static_cast<RealT>(0.05)};
        RealT RpermPE_{ZERO<RealT>};
        RealT Tpe_{static_cast<RealT>(0.05)};
        RealT Kp_{static_cast<RealT>(1.8)};
        RealT Ki_{static_cast<RealT>(0.25)};
        RealT Kd_{static_cast<RealT>(0.3)};
        RealT Td_{static_cast<RealT>(0.05)};
        RealT Tp_{static_cast<RealT>(0.05)};
        RealT Tdv_{static_cast<RealT>(0.05)};
        RealT Tg_{static_cast<RealT>(0.5)};
        RealT GTMXOP_{static_cast<RealT>(0.2)};
        RealT GTMXCL_{static_cast<RealT>(-0.2)};
        RealT Gmax_{ONE<RealT>};
        RealT Gmin_{ZERO<RealT>};
        RealT Dturb_{static_cast<RealT>(0.2)};
        RealT Tw_{ONE<RealT>};
        RealT SpeedDeadband_{ZERO<RealT>};
        RealT DPV_{ZERO<RealT>};
        RealT DICN_{ZERO<RealT>};
        RealT Gate1_{ZERO<RealT>};
        RealT Gate2_{static_cast<RealT>(0.25)};
        RealT Gate3_{static_cast<RealT>(0.5)};
        RealT Gate4_{static_cast<RealT>(0.75)};
        RealT Gate5_{ONE<RealT>};
        RealT FlowG1_{ZERO<RealT>};
        RealT FlowG2_{static_cast<RealT>(0.3)};
        RealT FlowG3_{static_cast<RealT>(0.55)};
        RealT FlowG4_{static_cast<RealT>(0.78)};
        RealT FlowG5_{ONE<RealT>};
        RealT FlowP1_{static_cast<RealT>(0.1)};
        RealT FlowP2_{static_cast<RealT>(0.2)};
        RealT FlowP3_{static_cast<RealT>(0.3)};
        RealT FlowP4_{static_cast<RealT>(0.4)};
        RealT FlowP5_{static_cast<RealT>(0.5)};
        RealT FlowP6_{static_cast<RealT>(0.6)};
        RealT FlowP7_{static_cast<RealT>(0.7)};
        RealT FlowP8_{static_cast<RealT>(0.8)};
        RealT FlowP9_{static_cast<RealT>(0.9)};
        RealT FlowP10_{ONE<RealT>};
        RealT PMECH1_{ZERO<RealT>};
        RealT PMECH2_{static_cast<RealT>(0.1)};
        RealT PMECH3_{static_cast<RealT>(0.21)};
        RealT PMECH4_{static_cast<RealT>(0.33)};
        RealT PMECH5_{static_cast<RealT>(0.46)};
        RealT PMECH6_{static_cast<RealT>(0.59)};
        RealT PMECH7_{static_cast<RealT>(0.72)};
        RealT PMECH8_{static_cast<RealT>(0.84)};
        RealT PMECH9_{static_cast<RealT>(0.94)};
        RealT PMECH10_{ONE<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT output_on_{ZERO<RealT>};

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
