/**
 * @file Wndtge.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the WNDTGE governor model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WNDTGE/WndtgeData.hpp>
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
      /// Internal variables of a `Wndtge`.
      enum class WndtgeInternalVariables : size_t
      {
        THETA,    ///< \f$\theta\f$ Blade pitch angle
        XP,       ///< \f$x_p\f$ Pitch-control integrator
        XT,       ///< \f$x_T\f$ Torque-control integrator (component base)
        XC,       ///< \f$x_c\f$ Pitch-compensation integrator
        PO,       ///< \f$P_\mathrm{o}\f$ Power order before the rate limit (component base)
        WREF,     ///< \f$\omega_\mathrm{ref}\f$ Speed reference
        OMEGAT,   ///< \f$\omega_t\f$ Turbine speed
        TWIST,    ///< \f$\theta_\mathrm{shaft}\f$ Shaft angle
        OMEGAG,   ///< \f$\omega_g\f$ Generator speed
        XW,       ///< \f$x_w\f$ Washout state (component base)
        RATIO,    ///< \f$\lambda\f$ Tip speed ratio
        PMECH,    ///< \f$P_\mathrm{m}\f$ Mechanical power (system base)
        THETAREF, ///< \f$\theta_\mathrm{cmd}\f$ Pitch command
        PORD,     ///< \f$P_\mathrm{ord}\f$ Active-power order (system base)
      };

      /// External signal variables of a `Wndtge`.
      enum class WndtgeExternalVariables : size_t
      {
        PELEC, ///< \f$P_\mathrm{e}\f$ Electrical power on system base
        PDBR,  ///< \f$P_\mathrm{dbr}\f$ Power of the dynamic braking resistor on system base
        VWIND, ///< \f$v_w\f$ Wind speed
      };

      /**
       * @brief GE wind-turbine model with wind power, rotor, pitch control and torque control.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Wndtge : public Component<scalar_type, index_type>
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
        using ModelDataT   = WndtgeData<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Wndtge, WndtgeData>;

      public:
        explicit Wndtge(const ModelDataT& data);
        ~Wndtge();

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

        /// Bisect a bracketed nondecreasing residual to machine rounding.
        template <typename FuncT>
        static RealT bisect(RealT a, RealT b, FuncT residual);

        /// Invert the smooth ramp on its positive range.
        RealT inverseRamp(RealT value) const;

        /// Invert the smooth low-value gate.
        RealT inverseMin(RealT value, RealT other, RealT on) const;

        /// Evaluate the wind power coefficient.
        __attribute__((always_inline)) inline ScalarT powerCoefficient(ScalarT ratio, ScalarT theta) const;

        /// Invert the smooth clamp on its closed range.
        RealT limiterInput(RealT value, RealT lower, RealT upper) const;

        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();

        RealT Usize_{static_cast<RealT>(1.5)};
        RealT Spdwl_{static_cast<RealT>(14.0)};
        RealT Tp_{static_cast<RealT>(0.3)};
        RealT Tpc_{static_cast<RealT>(0.05)};
        RealT Kpp_{static_cast<RealT>(150.0)};
        RealT Kip_{static_cast<RealT>(25.0)};
        RealT Kptrq_{static_cast<RealT>(3.0)};
        RealT Kitrq_{static_cast<RealT>(0.6)};
        RealT Kpc_{static_cast<RealT>(3.0)};
        RealT Kic_{static_cast<RealT>(30.0)};
        RealT PIMax_{static_cast<RealT>(27.0)};
        RealT PIMin_{ZERO<RealT>};
        RealT PIRat_{static_cast<RealT>(10.0)};
        RealT PWmax_{static_cast<RealT>(1.12)};
        RealT PWmin_{static_cast<RealT>(0.04)};
        RealT PWrat_{static_cast<RealT>(0.45)};
        RealT H_{static_cast<RealT>(4.33)};
        IdxT  Nmass_{2};
        RealT Hg_{static_cast<RealT>(0.62)};
        RealT Ktg_{static_cast<RealT>(1.11)};
        RealT Dtg_{static_cast<RealT>(1.5)};
        RealT Wbase_{static_cast<RealT>(125.66)};
        RealT Tw_{ONE<RealT>};
        IdxT  Apcflg_{0};
        RealT Tpav_{static_cast<RealT>(0.15)};
        RealT Pa_{ONE<RealT>};
        RealT Pbc_{static_cast<RealT>(0.95)};
        RealT Pd_{static_cast<RealT>(0.4)};
        RealT Fa_{static_cast<RealT>(0.96)};
        RealT Fb_{static_cast<RealT>(0.996)};
        RealT Fc_{static_cast<RealT>(1.004)};
        RealT Fd_{static_cast<RealT>(1.04)};
        RealT Pmax_{ONE<RealT>};
        RealT Pmin_{static_cast<RealT>(0.2)};
        RealT Kwi_{ZERO<RealT>};
        RealT dbwi_{static_cast<RealT>(0.0025)};
        RealT Tlpwi_{ONE<RealT>};
        RealT Twowi_{static_cast<RealT>(5.5)};
        RealT urlwi_{static_cast<RealT>(0.1)};
        RealT drlwi_{static_cast<RealT>(-1.0)};
        RealT Pmxwi_{static_cast<RealT>(0.1)};
        RealT Pmnwi_{ZERO<RealT>};
        IdxT  wfflg_{0};
        RealT Td1_{static_cast<RealT>(0.15)};
        RealT Tpset_{static_cast<RealT>(5.0)};

        /// Derived from the parameters and the initial operating point
        RealT two_mass_{ZERO<RealT>};
        RealT gain_gen_{ZERO<RealT>};
        RealT rotor_{ZERO<RealT>};
        RealT Kb_{ZERO<RealT>};
        RealT pstl_{ZERO<RealT>};

        /// Values of unattached signal inputs
        ScalarT pelec_set_{ZERO<RealT>};
        ScalarT pdbr_set_{ZERO<RealT>};
        ScalarT vwind_set_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
