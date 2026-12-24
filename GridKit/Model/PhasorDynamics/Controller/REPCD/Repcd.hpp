/**
 * @file Repcd.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the REPCD plant control model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REPCD/RepcdData.hpp>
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
      /// Internal variables of a `Repcd`.
      enum class RepcdInternalVariables : size_t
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
        QO1,   ///< \f$Q_{\mathrm{o},1}\f$ Reactive-power command of device 1 (system base)
        QO2,   ///< \f$Q_{\mathrm{o},2}\f$ Reactive-power command of device 2 (system base)
        QO3,   ///< \f$Q_{\mathrm{o},3}\f$ Reactive-power command of device 3 (system base)
        QO4,   ///< \f$Q_{\mathrm{o},4}\f$ Reactive-power command of device 4 (system base)
        QO5,   ///< \f$Q_{\mathrm{o},5}\f$ Reactive-power command of device 5 (system base)
        QO6,   ///< \f$Q_{\mathrm{o},6}\f$ Reactive-power command of device 6 (system base)
        PO1,   ///< \f$P_{\mathrm{o},1}\f$ Active-power command of device 1 (system base)
        PO2,   ///< \f$P_{\mathrm{o},2}\f$ Active-power command of device 2 (system base)
        PO3,   ///< \f$P_{\mathrm{o},3}\f$ Active-power command of device 3 (system base)
        PO4,   ///< \f$P_{\mathrm{o},4}\f$ Active-power command of device 4 (system base)
        PO5,   ///< \f$P_{\mathrm{o},5}\f$ Active-power command of device 5 (system base)
        PO6,   ///< \f$P_{\mathrm{o},6}\f$ Active-power command of device 6 (system base)
        QPI,   ///< \f$Q^\mathrm{PI}\f$ Reactive-loop control output (component base)
        PPI,   ///< \f$P^\mathrm{PI}\f$ Active-loop control output (component base)
        QEXT,  ///< \f$Q^\mathrm{ext}\f$ Plant reactive-power command (system base)
        PEXT,  ///< \f$P^\mathrm{ext}\f$ Plant active-power command (system base)
      };

      /// External signal variables of a `Repcd`.
      enum class RepcdExternalVariables : size_t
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
        QREF1,   ///< \f$Q_{\mathrm{ref},1}\f$ Reactive-command reference of device 1
        QREF2,   ///< \f$Q_{\mathrm{ref},2}\f$ Reactive-command reference of device 2
        QREF3,   ///< \f$Q_{\mathrm{ref},3}\f$ Reactive-command reference of device 3
        QREF4,   ///< \f$Q_{\mathrm{ref},4}\f$ Reactive-command reference of device 4
        QREF5,   ///< \f$Q_{\mathrm{ref},5}\f$ Reactive-command reference of device 5
        QREF6,   ///< \f$Q_{\mathrm{ref},6}\f$ Reactive-command reference of device 6
        PREF1,   ///< \f$P_{\mathrm{ref},1}\f$ Active-command reference of device 1
        PREF2,   ///< \f$P_{\mathrm{ref},2}\f$ Active-command reference of device 2
        PREF3,   ///< \f$P_{\mathrm{ref},3}\f$ Active-command reference of device 3
        PREF4,   ///< \f$P_{\mathrm{ref},4}\f$ Active-command reference of device 4
        PREF5,   ///< \f$P_{\mathrm{ref},5}\f$ Active-command reference of device 5
        PREF6,   ///< \f$P_{\mathrm{ref},6}\f$ Active-command reference of device 6
      };

      /**
       * @brief Renewable energy plant control model for several devices with rate limits and power feedforward.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Repcd : public Component<scalar_type, index_type>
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
        using ModelDataT   = RepcdData<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Repcd, RepcdData>;

      public:
        explicit Repcd(const ModelDataT& data);
        ~Repcd();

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

        bool  VcompFlag_{true};
        IdxT  RefFlag_{1};
        bool  Freqflag_{false};
        bool  Pefd_Flag_{true};
        bool  Ffwrd_Flag_{false};
        IdxT  MSSFlag_{0};
        bool  QVFlag_{true};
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
        RealT dbd1_{ZERO<RealT>};
        RealT dbd2_{ZERO<RealT>};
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
        RealT Vfreq_{static_cast<RealT>(0.3)};
        RealT dfmax_{static_cast<RealT>(99.0)};
        RealT dfmin_{static_cast<RealT>(-99.0)};
        RealT MVABase_{static_cast<RealT>(100.0)};
        RealT frmax_{static_cast<RealT>(99.0)};
        RealT frmin_{static_cast<RealT>(-99.0)};
        RealT Vfrzhigh_{static_cast<RealT>(1.3)};
        RealT MVABase1_{static_cast<RealT>(100.0)};
        RealT Kz1_{ONE<RealT>};
        RealT Tz1_{static_cast<RealT>(0.05)};
        RealT Pmax1_{ONE<RealT>};
        RealT Pmin1_{ZERO<RealT>};
        RealT Kw1_{ONE<RealT>};
        RealT Tw1_{static_cast<RealT>(0.05)};
        RealT Qmax1_{static_cast<RealT>(0.436)};
        RealT Qmin1_{static_cast<RealT>(-0.436)};
        RealT MVABase2_{ZERO<RealT>};
        RealT Kz2_{ZERO<RealT>};
        RealT Tz2_{static_cast<RealT>(0.05)};
        RealT Pmax2_{ONE<RealT>};
        RealT Pmin2_{ZERO<RealT>};
        RealT Kw2_{ZERO<RealT>};
        RealT Tw2_{static_cast<RealT>(0.05)};
        RealT Qmax2_{static_cast<RealT>(0.436)};
        RealT Qmin2_{static_cast<RealT>(-0.436)};
        RealT MVABase3_{ZERO<RealT>};
        RealT Kz3_{ZERO<RealT>};
        RealT Tz3_{static_cast<RealT>(0.05)};
        RealT Pmax3_{ONE<RealT>};
        RealT Pmin3_{ZERO<RealT>};
        RealT Kw3_{ZERO<RealT>};
        RealT Tw3_{static_cast<RealT>(0.05)};
        RealT Qmax3_{static_cast<RealT>(0.436)};
        RealT Qmin3_{static_cast<RealT>(-0.436)};
        RealT MVABase4_{ZERO<RealT>};
        RealT Kz4_{ZERO<RealT>};
        RealT Tz4_{static_cast<RealT>(0.05)};
        RealT Pmax4_{ONE<RealT>};
        RealT Pmin4_{ZERO<RealT>};
        RealT Kw4_{ZERO<RealT>};
        RealT Tw4_{static_cast<RealT>(0.05)};
        RealT Qmax4_{static_cast<RealT>(0.436)};
        RealT Qmin4_{static_cast<RealT>(-0.436)};
        RealT MVABase5_{ZERO<RealT>};
        RealT Kz5_{ZERO<RealT>};
        RealT Tz5_{static_cast<RealT>(0.05)};
        RealT Pmax5_{ONE<RealT>};
        RealT Pmin5_{ZERO<RealT>};
        RealT Kw5_{ZERO<RealT>};
        RealT Tw5_{static_cast<RealT>(0.05)};
        RealT Qmax5_{static_cast<RealT>(0.436)};
        RealT Qmin5_{static_cast<RealT>(-0.436)};
        RealT MVABase6_{ZERO<RealT>};
        RealT Kz6_{ZERO<RealT>};
        RealT Tz6_{static_cast<RealT>(0.05)};
        RealT Pmax6_{ONE<RealT>};
        RealT Pmin6_{ZERO<RealT>};
        RealT Kw6_{ZERO<RealT>};
        RealT Tw6_{static_cast<RealT>(0.05)};
        RealT Qmax6_{static_cast<RealT>(0.436)};
        RealT Qmin6_{static_cast<RealT>(-0.436)};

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
        RealT volt_on_{ZERO<RealT>};
        RealT Wq1_{ZERO<RealT>};
        RealT Wq2_{ZERO<RealT>};
        RealT Wq3_{ZERO<RealT>};
        RealT Wq4_{ZERO<RealT>};
        RealT Wq5_{ZERO<RealT>};
        RealT Wq6_{ZERO<RealT>};
        RealT Wp1_{ZERO<RealT>};
        RealT Wp2_{ZERO<RealT>};
        RealT Wp3_{ZERO<RealT>};
        RealT Wp4_{ZERO<RealT>};
        RealT Wp5_{ZERO<RealT>};
        RealT Wp6_{ZERO<RealT>};
        RealT Qhi1_{ZERO<RealT>};
        RealT Qlo1_{ZERO<RealT>};
        RealT Phi1_{ZERO<RealT>};
        RealT Plo1_{ZERO<RealT>};
        RealT Qhi2_{ZERO<RealT>};
        RealT Qlo2_{ZERO<RealT>};
        RealT Phi2_{ZERO<RealT>};
        RealT Plo2_{ZERO<RealT>};
        RealT Qhi3_{ZERO<RealT>};
        RealT Qlo3_{ZERO<RealT>};
        RealT Phi3_{ZERO<RealT>};
        RealT Plo3_{ZERO<RealT>};
        RealT Qhi4_{ZERO<RealT>};
        RealT Qlo4_{ZERO<RealT>};
        RealT Phi4_{ZERO<RealT>};
        RealT Plo4_{ZERO<RealT>};
        RealT Qhi5_{ZERO<RealT>};
        RealT Qlo5_{ZERO<RealT>};
        RealT Phi5_{ZERO<RealT>};
        RealT Plo5_{ZERO<RealT>};
        RealT Qhi6_{ZERO<RealT>};
        RealT Qlo6_{ZERO<RealT>};
        RealT Phi6_{ZERO<RealT>};
        RealT Plo6_{ZERO<RealT>};
        RealT Cq_{ZERO<RealT>};
        RealT Qext_{ZERO<RealT>};
        RealT Pext_{ZERO<RealT>};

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
        ScalarT qref1_set_{ZERO<RealT>};
        ScalarT qref2_set_{ZERO<RealT>};
        ScalarT qref3_set_{ZERO<RealT>};
        ScalarT qref4_set_{ZERO<RealT>};
        ScalarT qref5_set_{ZERO<RealT>};
        ScalarT qref6_set_{ZERO<RealT>};
        ScalarT pref1_set_{ZERO<RealT>};
        ScalarT pref2_set_{ZERO<RealT>};
        ScalarT pref3_set_{ZERO<RealT>};
        ScalarT pref4_set_{ZERO<RealT>};
        ScalarT pref5_set_{ZERO<RealT>};
        ScalarT pref6_set_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
