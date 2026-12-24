/**
 * @file Ggov2.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the GGOV2 governor model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/GGOV2/Ggov2Data.hpp>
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
      /// Internal variables of a `Ggov2`.
      enum class Ggov2InternalVariables : size_t
      {
        PMEAS,  ///< \f$P_\mathrm{elec}^\mathrm{meas}\f$ Measured electrical power (component base)
        XD,     ///< \f$x_D\f$ Governor differential control state
        XI,     ///< \f$x_I\f$ Governor integral control state (component base)
        XACT,   ///< \f$x_\mathrm{act}\f$ Turbine actuator or valve stroke (component base)
        XTURB,  ///< \f$x_\mathrm{turb}\f$ Turbine lead-lag state (component base)
        XLOAD,  ///< \f$x_\mathrm{load}\f$ Turbine load-limiter lag state (component base)
        XLDINT, ///< \f$x_\mathrm{ldint}\f$ Turbine load integral-control state (component base)
        XMW,    ///< \f$x_\mathrm{mw}\f$ Supervisory load-control state
        XACC,   ///< \f$x_\mathrm{acc}\f$ Acceleration-control state
        XTEMP,  ///< \f$x_\mathrm{temp}\f$ Temperature-detection lead-lag state (component base)
        XTRACK, ///< \f$x_\mathrm{sr}\f$ Tracked fuel demand of the acceleration control (component base)
        VLIM,   ///< \f$V_\mathrm{lim}\f$ Frequency-dependent valve limit (component base)
        VSET,   ///< \f$V_\mathrm{f}\f$ Valve limit at the present frequency (component base)
        EG,     ///< \f$e_G\f$ Limited governor error
        FSRN,   ///< \f$f_\mathrm{srn}\f$ Normal governor request (component base)
        FSRA,   ///< \f$f_\mathrm{sra}\f$ Acceleration-control request (component base)
        FSRT,   ///< \f$f_\mathrm{srt}\f$ Temperature/load request (component base)
        FSR,    ///< \f$f_\mathrm{sr}\f$ Selected governor request (component base)
        PMECH,  ///< \f$P_\mathrm{m}\f$ Mechanical power (system base)
      };

      /// External signal variables of a `Ggov2`.
      enum class Ggov2ExternalVariables : size_t
      {
        PREF,   ///< \f$P_\mathrm{ref}\f$ Governor reference on system base
        PAUX,   ///< \f$P_\mathrm{aux}\f$ Auxiliary power input on system base
        PMWSET, ///< \f$P_\mathrm{mwset}\f$ Supervisory MW setpoint on system base
        PELEC,  ///< \f$P_\mathrm{elec}\f$ Electrical active power on system base
        LDREF,  ///< \f$L_\mathrm{dref}^\mathrm{ext}\f$ External load reference on system base
        OMEGA,  ///< \f$\omega\f$ Machine speed deviation
      };

      /**
       * @brief General governor-turbine model with a frequency-dependent valve limit.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Ggov2 : public Component<scalar_type, index_type>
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
        using ModelDataT   = Ggov2Data<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Ggov2, Ggov2Data>;

      public:
        explicit Ggov2(const ModelDataT& data);
        ~Ggov2();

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

        /// Invert the smooth ramp on its positive range.
        RealT inverseRamp(RealT value) const;

        /// Invert the smooth low-value gate.
        RealT inverseMin(RealT value, RealT other, RealT on) const;

        /// Bisect a bracketed nondecreasing residual to machine rounding.
        template <typename FuncT>
        static RealT bisect(RealT a, RealT b, FuncT residual);

        /// Apply the deadband and the limits to the governor error.
        __attribute__((always_inline)) inline ScalarT limitError(ScalarT error) const;

        /// Invert the deadband and the limits of the governor error.
        RealT inverseError(RealT value) const;

        /// Smooth clamp below a moving limit.
        static __attribute__((always_inline)) inline ScalarT clampMoving(ScalarT x, RealT lower, ScalarT upper);

        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();

        IdxT  Rselect_{1};
        IdxT  Flag_{1};
        RealT R_{static_cast<RealT>(0.04)};
        RealT Tpelec_{ONE<RealT>};
        RealT Maxerr_{static_cast<RealT>(0.05)};
        RealT Minerr_{static_cast<RealT>(-0.05)};
        RealT Kpgov_{static_cast<RealT>(10.0)};
        RealT Kigov_{static_cast<RealT>(2.0)};
        RealT Kdgov_{ZERO<RealT>};
        RealT Tdgov_{ONE<RealT>};
        RealT Vmax_{ONE<RealT>};
        RealT Vmin_{static_cast<RealT>(0.15)};
        RealT Tact_{static_cast<RealT>(0.5)};
        RealT Kturb_{static_cast<RealT>(1.5)};
        RealT Wfnl_{static_cast<RealT>(0.2)};
        RealT Tb_{static_cast<RealT>(0.1)};
        RealT Tc_{ZERO<RealT>};
        RealT Teng_{ZERO<RealT>};
        RealT Tfload_{static_cast<RealT>(3.0)};
        RealT Kpload_{static_cast<RealT>(2.0)};
        RealT Kiload_{static_cast<RealT>(0.67)};
        RealT Ldref_{ONE<RealT>};
        RealT Dm_{ZERO<RealT>};
        RealT Ropen_{static_cast<RealT>(0.1)};
        RealT Rclose_{static_cast<RealT>(-0.1)};
        RealT Kimw_{ZERO<RealT>};
        RealT Aset_{static_cast<RealT>(0.01)};
        RealT Ka_{static_cast<RealT>(10.0)};
        RealT Ta_{static_cast<RealT>(0.1)};
        RealT Db_{ZERO<RealT>};
        RealT Tsa_{static_cast<RealT>(4.0)};
        RealT Tsb_{static_cast<RealT>(5.0)};
        RealT Rup_{static_cast<RealT>(99.0)};
        RealT Rdown_{static_cast<RealT>(-99.0)};
        RealT Prate_{static_cast<RealT>(0.017)};
        RealT Flim1_{static_cast<RealT>(59.0)};
        RealT Plim1_{static_cast<RealT>(0.8325)};
        RealT Flim2_{ZERO<RealT>};
        RealT Plim2_{ZERO<RealT>};
        RealT Flim3_{ZERO<RealT>};
        RealT Plim3_{ZERO<RealT>};
        RealT Flim4_{ZERO<RealT>};
        RealT Plim4_{ZERO<RealT>};
        RealT Flim5_{ZERO<RealT>};
        RealT Plim5_{ZERO<RealT>};
        RealT Flim6_{ZERO<RealT>};
        RealT Plim6_{ZERO<RealT>};
        RealT Flim7_{ZERO<RealT>};
        RealT Plim7_{ZERO<RealT>};
        RealT Flim8_{ZERO<RealT>};
        RealT Plim8_{ZERO<RealT>};
        RealT Flim9_{ZERO<RealT>};
        RealT Plim9_{ZERO<RealT>};
        RealT Flim10_{ZERO<RealT>};
        RealT Plim10_{ZERO<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT pe_on_{ZERO<RealT>};
        RealT valve_on_{ZERO<RealT>};
        RealT out_on_{ZERO<RealT>};
        RealT speed_on_{ZERO<RealT>};
        RealT acc_on_{ZERO<RealT>};
        RealT rate_gov_{ZERO<RealT>};
        RealT int_gov_{ZERO<RealT>};
        RealT rate_load_{ZERO<RealT>};
        RealT int_load_{ZERO<RealT>};
        RealT damping_{ZERO<RealT>};
        RealT exponent_{ZERO<RealT>};
        RealT ldref_on_{ZERO<RealT>};

        /// Values of unattached signal inputs
        ScalarT pref_set_{ZERO<RealT>};
        ScalarT paux_set_{ZERO<RealT>};
        ScalarT pmwset_set_{ZERO<RealT>};
        ScalarT pelec_set_{ZERO<RealT>};
        ScalarT ldref_set_{ZERO<RealT>};
        ScalarT omega_set_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
