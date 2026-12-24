/**
 * @file Ccbt1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the CCBT1 governor model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/CCBT1/Ccbt1Data.hpp>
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
      /// Internal variables of a `Ccbt1`.
      enum class Ccbt1InternalVariables : size_t
      {
        PRH,   ///< \f$P_\mathrm{RH}\f$ Reheater power (component base)
        VALVE, ///< \f$V\f$ Valve position
        X1,    ///< \f$x_1\f$ Turbine pressure controller integral
        X2,    ///< \f$x_2\f$ Boiler pressure controller integral
        X3,    ///< \f$x_3\f$ Boiler load controller integral
        X4,    ///< \f$x_4\f$ Boiler fuel controller integral
        X5,    ///< \f$x_5\f$ Turbine load controller integral
        X6,    ///< \f$x_6\f$ Load turbine controller integral
        Y1,    ///< \f$y_1\f$ Turbine pressure controller output
        Y2,    ///< \f$y_2\f$ Boiler pressure controller output
        Y3,    ///< \f$y_3\f$ Boiler load controller output
        Y4,    ///< \f$y_4\f$ Boiler fuel controller output
        Y5,    ///< \f$y_5\f$ Turbine load controller output
        Y6,    ///< \f$y_6\f$ Load turbine controller output
        X7,    ///< \f$x_7\f$ Steam flow feedforward derivative state
        XF,    ///< \f$x_\mathrm{F}\f$ Fuel flow
        XW,    ///< \f$x_\mathrm{W}\f$ Steam generation
        PDRUM, ///< \f$p_\mathrm{D}\f$ Drum pressure
        XPLM,  ///< \f$x_\mathrm{PLM}\f$ Low steam pressure limiter state
        PMEAS, ///< \f$P^\mathrm{meas}\f$ Filtered electrical power (component base)
        XG,    ///< \f$x_\mathrm{G}\f$ Governor integral
        ROOT,  ///< \f$r_p\f$ Square root of the steam pressure
        FLOW,  ///< \f$m\f$ Steam flow
        PMECH, ///< \f$P_\mathrm{m}\f$ Mechanical power (system base)
      };

      /// External signal variables of a `Ccbt1`.
      enum class Ccbt1ExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        PELEC, ///< \f$P_\mathrm{e}\f$ Machine electrical power on system base
        PREF,  ///< \f$P^\mathrm{ref}\f$ Load reference on system base
        WREF,  ///< \f$\omega_\mathrm{ref}\f$ Governor speed reference, deviation from synchronous speed
        PAUX,  ///< \f$P^\mathrm{aux}\f$ Auxiliary load reference on system base
      };

      /**
       * @brief Steam plant boiler, turbine and governor model with coordinated controls.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Ccbt1 : public Component<scalar_type, index_type>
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
        using ModelDataT   = Ccbt1Data<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Ccbt1, Ccbt1Data>;

      public:
        explicit Ccbt1(const ModelDataT& data);
        ~Ccbt1();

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

        /// Smooth nonnegative square root.
        static __attribute__((always_inline)) inline ScalarT sqrtramp(ScalarT x);

        /// Evaluate the valve characteristic.
        __attribute__((always_inline)) inline ScalarT flowArea(ScalarT valve) const;

        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();

        RealT Trate_{static_cast<RealT>(100.0)};
        IdxT  data_{0};
        RealT rvalve_{static_cast<RealT>(0.05)};
        RealT rpelec_{ZERO<RealT>};
        RealT tpelec_{ONE<RealT>};
        RealT tg_{static_cast<RealT>(0.2)};
        RealT kpgov_{static_cast<RealT>(10.0)};
        RealT kigov_{static_cast<RealT>(2.0)};
        RealT vmax_{ONE<RealT>};
        RealT vmin_{ZERO<RealT>};
        RealT ah_{static_cast<RealT>(0.3)};
        RealT trh_{static_cast<RealT>(8.0)};
        IdxT  ref_{0};
        RealT kp1_{ZERO<RealT>};
        RealT ki1_{ZERO<RealT>};
        RealT max1_{ONE<RealT>};
        RealT min1_{static_cast<RealT>(-1.0)};
        RealT rmax1_{static_cast<RealT>(0.5)};
        RealT rmin1_{static_cast<RealT>(-0.5)};
        RealT kp2_{static_cast<RealT>(2.0)};
        RealT ki2_{static_cast<RealT>(0.02)};
        RealT max2_{ONE<RealT>};
        RealT min2_{static_cast<RealT>(-1.0)};
        RealT rmax2_{static_cast<RealT>(0.5)};
        RealT rmin2_{static_cast<RealT>(-0.5)};
        RealT kp3_{ZERO<RealT>};
        RealT ki3_{ZERO<RealT>};
        RealT max3_{ONE<RealT>};
        RealT min3_{static_cast<RealT>(-1.0)};
        RealT rmax3_{static_cast<RealT>(0.5)};
        RealT rmin3_{static_cast<RealT>(-0.5)};
        RealT kp4_{ONE<RealT>};
        RealT ki4_{static_cast<RealT>(0.1)};
        RealT max4_{static_cast<RealT>(1.1)};
        RealT min4_{ZERO<RealT>};
        RealT rmax4_{static_cast<RealT>(0.5)};
        RealT rmin4_{static_cast<RealT>(-0.5)};
        RealT kp5_{static_cast<RealT>(0.01)};
        RealT ki5_{static_cast<RealT>(0.001)};
        RealT max5_{static_cast<RealT>(0.1)};
        RealT min5_{static_cast<RealT>(-0.1)};
        RealT rmax5_{static_cast<RealT>(0.5)};
        RealT rmin5_{static_cast<RealT>(-0.5)};
        RealT kp6_{ZERO<RealT>};
        RealT ki6_{ZERO<RealT>};
        RealT max6_{ONE<RealT>};
        RealT min6_{static_cast<RealT>(-1.0)};
        RealT rmax6_{static_cast<RealT>(0.5)};
        RealT rmin6_{static_cast<RealT>(-0.5)};
        RealT kp7_{ONE<RealT>};
        RealT kd7_{ZERO<RealT>};
        RealT max7_{static_cast<RealT>(1.1)};
        RealT min7_{ZERO<RealT>};
        RealT td7_{static_cast<RealT>(10.0)};
        RealT kplm_{ONE<RealT>};
        RealT plmref_{static_cast<RealT>(0.9)};
        RealT tf_{static_cast<RealT>(20.0)};
        RealT tw_{static_cast<RealT>(5.0)};
        RealT td_{static_cast<RealT>(100.0)};
        RealT kp_{static_cast<RealT>(0.1)};
        RealT kb_{static_cast<RealT>(20.0)};
        RealT dbd_{ZERO<RealT>};
        IdxT  flag_{0};
        RealT dref_{ZERO<RealT>};
        RealT gv1_{ZERO<RealT>};
        RealT gvb1_{ZERO<RealT>};
        RealT p0_{ONE<RealT>};
        RealT h1_{static_cast<RealT>(0.5)};
        RealT p1_{ONE<RealT>};
        RealT h2_{ONE<RealT>};
        RealT p2_{ONE<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT Ty_{ZERO<RealT>};
        RealT Tplm_{ZERO<RealT>};
        RealT on1_{ZERO<RealT>};
        RealT on2_{ZERO<RealT>};
        RealT on3_{ZERO<RealT>};
        RealT on4_{ZERO<RealT>};
        RealT on5_{ZERO<RealT>};
        RealT on6_{ZERO<RealT>};
        RealT on7_{ZERO<RealT>};
        RealT slope1_{ZERO<RealT>};
        RealT slope2_{ZERO<RealT>};
        RealT pressref_{ZERO<RealT>};
        RealT bias_{ZERO<RealT>};
        RealT vbias_{ZERO<RealT>};

        /// Values of unattached signal inputs
        ScalarT omega_set_{ZERO<RealT>};
        ScalarT pelec_set_{ZERO<RealT>};
        ScalarT pref_set_{ZERO<RealT>};
        ScalarT wref_set_{ZERO<RealT>};
        ScalarT paux_set_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
