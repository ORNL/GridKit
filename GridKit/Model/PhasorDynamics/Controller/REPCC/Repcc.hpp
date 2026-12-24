/**
 * @file Repcc.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the REPCC plant control model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REPCC/RepccData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNodeSet.hpp>
#include <GridKit/Model/PhasorDynamics/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    class BusBase;

    template <typename scalar_type, typename index_type>
    class SignalNode;

    namespace Controller
    {
      /// Internal variables of a `Repcc`.
      enum class RepccInternalVariables : size_t
      {
        VMEAS, ///< \f$V^\mathrm{meas}\f$ Filtered compensated voltage
        QMEAS, ///< \f$Q^\mathrm{meas}\f$ Filtered reactive power (component base)
        XPIQ,  ///< \f$x_Q^\mathrm{PI}\f$ Reactive-loop integrator (component base)
        XQLAG, ///< \f$x_Q^\mathrm{lag}\f$ Reactive-command lead-lag state (component base)
        PMEAS, ///< \f$P^\mathrm{meas}\f$ Filtered active power (component base)
        XPIP,  ///< \f$x_P^\mathrm{PI}\f$ Active-loop integrator (component base)
        PLAG,  ///< \f$P^\mathrm{lag}\f$ Active-power command (component base)
        QCOMP, ///< \f$Q_\mathrm{comp}\f$ Reactive droop voltage
        VREG,  ///< \f$V_\mathrm{reg}\f$ Filtered regulated-bus voltage
        FMEAS, ///< \f$f^\mathrm{meas}\f$ Filtered frequency
        PSET,  ///< \f$P_\mathrm{plant}^\mathrm{rl}\f$ Rate-limited plant active-power reference (component base)
        QSET,  ///< \f$Q_\mathrm{ref}^\mathrm{rl}\f$ Rate-limited reactive-power reference (component base)
        QRL,   ///< \f$Q^\mathrm{rl}\f$ Rate-limited reactive-power command (component base)
        QPI,   ///< \f$Q^\mathrm{PI}\f$ Reactive-loop control output (component base)
        PPI,   ///< \f$P^\mathrm{PI}\f$ Active-loop control output (component base)
        QEXT,  ///< \f$Q^\mathrm{ext}\f$ Reactive-power command (system base)
        PEXT,  ///< \f$P^\mathrm{ext}\f$ Active-power command (system base)
      };

      /// External signal variables of a `Repcc`.
      enum class RepccExternalVariables : size_t
      {
        IR,      ///< \f$I_r\f$ Branch current, real component on system base
        II,      ///< \f$I_i\f$ Branch current, imaginary component on system base
        PMW,     ///< \f$P\f$ Branch active power on system base
        QMV,     ///< \f$Q\f$ Branch reactive power on system base
        FREQ,    ///< \f$f\f$ Bus frequency
        VAUX,    ///< \f$V^\mathrm{aux}\f$ Auxiliary voltage signal
        QAUX,    ///< \f$Q^\mathrm{aux}\f$ Auxiliary reactive-power signal on system base
        PAUX,    ///< \f$P^\mathrm{aux}\f$ Auxiliary active-power signal on system base
        VREF,    ///< \f$V^\mathrm{ref}\f$ Voltage reference
        QREF,    ///< \f$Q^\mathrm{ref}\f$ Reactive-power reference on system base
        QPRATIO, ///< \f$\rho^\mathrm{ref}\f$ Ratio of reactive to active power
        PREF,    ///< \f$P_\mathrm{plant}^\mathrm{ref}\f$ Plant active-power reference on system base
        FREQREF, ///< \f$f^\mathrm{ref}\f$ Frequency reference
      };

      /**
       * @brief Renewable energy plant control model with rate limits and power feedforward.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Repcc : public Component<scalar_type, index_type>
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
        using Component<scalar_type, index_type>::wb_;
        using Component<scalar_type, index_type>::ws_;
        using Component<scalar_type, index_type>::ws_indices_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = RepccData<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Repcc, RepccData>;

      public:
        explicit Repcc(const ModelDataT& data);
        ~Repcc();

        int setGridKitComponentID(IdxT component_id) override final;
        int allocate() override final;
        int initialize() override final;
        int tagDifferentiable() override final;
        int setAbsoluteTolerance(RealT rel_tol) override final;
        int evaluateResidual() override final;
        int evaluateJacobian() override final;

        Model::ConfigurationChecks verify() const override final;
        int                        setSignalIndices() override final;

        BusPortsT& getBusPorts()
        {
          return bus_ports_;
        }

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

        /// Smooth asymmetric frequency-droop response.
        static __attribute__((always_inline)) inline ScalarT droop(ScalarT error, RealT down, RealT up);

        /// Bisect a bracketed nondecreasing residual to machine rounding.
        template <typename FuncT>
        static RealT bisect(RealT a, RealT b, FuncT residual);

        /// Invert the smooth offset deadband.
        static RealT inverseDeadband(RealT value, RealT lower, RealT upper);

        ScalarT& Vr();
        ScalarT& Vi();

        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();

        bool  Pefd_Flag_{true};
        bool  Ffwrd_Flag_{false};
        IdxT  RefFlag_{1};
        bool  VcompFlag_{true};
        bool  Freqflag_{false};
        RealT Tfltr_{static_cast<RealT>(0.05)};
        RealT Kp_{ONE<RealT>};
        RealT Ki_{static_cast<RealT>(0.5)};
        RealT Tft_{ZERO<RealT>};
        RealT Tfv_{static_cast<RealT>(0.1)};
        RealT Vfrz_{static_cast<RealT>(0.7)};
        RealT Rc_{ZERO<RealT>};
        RealT Xc_{ZERO<RealT>};
        RealT Kc_{static_cast<RealT>(0.02)};
        RealT emax_{static_cast<RealT>(0.1)};
        RealT emin_{static_cast<RealT>(-0.1)};
        RealT dbd_{ZERO<RealT>};
        RealT Qvmax_{static_cast<RealT>(0.436)};
        RealT Qvmin_{static_cast<RealT>(-0.436)};
        RealT Kpg_{static_cast<RealT>(0.1)};
        RealT Kig_{static_cast<RealT>(0.05)};
        RealT Tp_{static_cast<RealT>(0.25)};
        RealT fdbd1_{static_cast<RealT>(-0.0006)};
        RealT fdbd2_{static_cast<RealT>(0.0006)};
        RealT femax_{static_cast<RealT>(99.0)};
        RealT femin_{static_cast<RealT>(-99.0)};
        RealT Pmax_{ONE<RealT>};
        RealT Pmin_{ZERO<RealT>};
        RealT Tlag_{static_cast<RealT>(0.1)};
        RealT Ddn_{static_cast<RealT>(20.0)};
        RealT Dup_{ZERO<RealT>};
        RealT MVABase_{static_cast<RealT>(100.0)};
        RealT Vrefmax_{static_cast<RealT>(1.1)};
        RealT Vrefmin_{static_cast<RealT>(0.9)};
        RealT Qrefmax_{static_cast<RealT>(0.436)};
        RealT Qrefmin_{static_cast<RealT>(-0.436)};
        RealT dqrefmax_{static_cast<RealT>(99.0)};
        RealT dqrefmin_{static_cast<RealT>(-99.0)};
        RealT qvrmax_{static_cast<RealT>(99.0)};
        RealT qvrmin_{static_cast<RealT>(-99.0)};
        RealT dprmax_{static_cast<RealT>(99.0)};
        RealT dprmin_{static_cast<RealT>(-99.0)};
        RealT pfmax_{static_cast<RealT>(0.9)};
        RealT pfmin_{static_cast<RealT>(0.9)};
        RealT Prmax_{static_cast<RealT>(99.0)};
        RealT Prmin_{static_cast<RealT>(-99.0)};
        RealT PImax_{ONE<RealT>};
        RealT PImin_{static_cast<RealT>(-1.0)};
        RealT Tc_{static_cast<RealT>(0.05)};
        RealT Tfrz_{ZERO<RealT>};
        RealT Tfrq_{static_cast<RealT>(0.05)};
        RealT dfmax_{static_cast<RealT>(99.0)};
        RealT dfmin_{static_cast<RealT>(-99.0)};
        IdxT  MSSFlag_{0};
        bool  QVFlag_{true};
        RealT Vfreq_{static_cast<RealT>(0.3)};
        RealT frmax_{static_cast<RealT>(99.0)};
        RealT frmin_{static_cast<RealT>(-99.0)};

        /// Derived from the parameters and the initial operating point
        RealT v_on_{ZERO<RealT>};
        RealT q_on_{ZERO<RealT>};
        RealT pf_on_{ZERO<RealT>};
        RealT comp_on_{ZERO<RealT>};
        RealT freq_on_{ZERO<RealT>};
        RealT qv_on_{ZERO<RealT>};
        RealT pe_on_{ZERO<RealT>};
        RealT ff_on_{ZERO<RealT>};
        RealT Trl_{ZERO<RealT>};
        RealT rmax_{ZERO<RealT>};
        RealT rmin_{ZERO<RealT>};
        RealT Lmax_{ZERO<RealT>};
        RealT Lmin_{ZERO<RealT>};
        RealT W0_{ZERO<RealT>};
        RealT rateq_{ZERO<RealT>};
        RealT intq_{ZERO<RealT>};
        RealT ratep_{ZERO<RealT>};
        RealT intp_{ZERO<RealT>};

        /// Values of unattached signal inputs
        ScalarT ir_set_{ZERO<RealT>};
        ScalarT ii_set_{ZERO<RealT>};
        ScalarT pmw_set_{ZERO<RealT>};
        ScalarT qmv_set_{ZERO<RealT>};
        ScalarT freq_set_{ONE<RealT>};
        ScalarT vaux_set_{ZERO<RealT>};
        ScalarT qaux_set_{ZERO<RealT>};
        ScalarT paux_set_{ZERO<RealT>};
        ScalarT vref_set_{ZERO<RealT>};
        ScalarT qref_set_{ZERO<RealT>};
        ScalarT qpratio_set_{ZERO<RealT>};
        ScalarT pref_set_{ZERO<RealT>};
        ScalarT freqref_set_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
