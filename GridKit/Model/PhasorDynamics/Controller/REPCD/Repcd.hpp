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
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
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

      /// External variables of a `Repcd`.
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
        VR,
        VI,
      };

      enum class RepcdCouplingTerms : size_t
      {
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
        using Component<scalar_type, index_type>::size_;
        using Component<scalar_type, index_type>::w_size_;
        using Component<scalar_type, index_type>::h_size_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;
        using Component<scalar_type, index_type>::w_;
        using Component<scalar_type, index_type>::tag_;
        using Component<scalar_type, index_type>::y_indices_;
        using Component<scalar_type, index_type>::w_indices_;
        using Component<scalar_type, index_type>::freq_system_base_;
        using Component<scalar_type, index_type>::va_component_base_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = typename RepcdData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Repcd, RepcdData>;

        static constexpr auto VMEAS = static_cast<size_t>(RepcdInternalVariables::VMEAS);
        static constexpr auto QMEAS = static_cast<size_t>(RepcdInternalVariables::QMEAS);
        static constexpr auto XPIQ  = static_cast<size_t>(RepcdInternalVariables::XPIQ);
        static constexpr auto XQLAG = static_cast<size_t>(RepcdInternalVariables::XQLAG);
        static constexpr auto PMEAS = static_cast<size_t>(RepcdInternalVariables::PMEAS);
        static constexpr auto XPIP  = static_cast<size_t>(RepcdInternalVariables::XPIP);
        static constexpr auto PLAG  = static_cast<size_t>(RepcdInternalVariables::PLAG);
        static constexpr auto QCOMP = static_cast<size_t>(RepcdInternalVariables::QCOMP);
        static constexpr auto VREG  = static_cast<size_t>(RepcdInternalVariables::VREG);
        static constexpr auto FMEAS = static_cast<size_t>(RepcdInternalVariables::FMEAS);
        static constexpr auto PSET  = static_cast<size_t>(RepcdInternalVariables::PSET);
        static constexpr auto QSET  = static_cast<size_t>(RepcdInternalVariables::QSET);
        static constexpr auto QRL   = static_cast<size_t>(RepcdInternalVariables::QRL);
        static constexpr auto QO1   = static_cast<size_t>(RepcdInternalVariables::QO1);
        static constexpr auto QO2   = static_cast<size_t>(RepcdInternalVariables::QO2);
        static constexpr auto QO3   = static_cast<size_t>(RepcdInternalVariables::QO3);
        static constexpr auto QO4   = static_cast<size_t>(RepcdInternalVariables::QO4);
        static constexpr auto QO5   = static_cast<size_t>(RepcdInternalVariables::QO5);
        static constexpr auto QO6   = static_cast<size_t>(RepcdInternalVariables::QO6);
        static constexpr auto PO1   = static_cast<size_t>(RepcdInternalVariables::PO1);
        static constexpr auto PO2   = static_cast<size_t>(RepcdInternalVariables::PO2);
        static constexpr auto PO3   = static_cast<size_t>(RepcdInternalVariables::PO3);
        static constexpr auto PO4   = static_cast<size_t>(RepcdInternalVariables::PO4);
        static constexpr auto PO5   = static_cast<size_t>(RepcdInternalVariables::PO5);
        static constexpr auto PO6   = static_cast<size_t>(RepcdInternalVariables::PO6);
        static constexpr auto QPI   = static_cast<size_t>(RepcdInternalVariables::QPI);
        static constexpr auto PPI   = static_cast<size_t>(RepcdInternalVariables::PPI);
        static constexpr auto QEXT  = static_cast<size_t>(RepcdInternalVariables::QEXT);
        static constexpr auto PEXT  = static_cast<size_t>(RepcdInternalVariables::PEXT);

        static constexpr auto IR      = static_cast<size_t>(RepcdExternalVariables::IR);
        static constexpr auto II      = static_cast<size_t>(RepcdExternalVariables::II);
        static constexpr auto PMW     = static_cast<size_t>(RepcdExternalVariables::PMW);
        static constexpr auto QMV     = static_cast<size_t>(RepcdExternalVariables::QMV);
        static constexpr auto FREQ    = static_cast<size_t>(RepcdExternalVariables::FREQ);
        static constexpr auto VAUX    = static_cast<size_t>(RepcdExternalVariables::VAUX);
        static constexpr auto QAUX    = static_cast<size_t>(RepcdExternalVariables::QAUX);
        static constexpr auto PAUX    = static_cast<size_t>(RepcdExternalVariables::PAUX);
        static constexpr auto VREF    = static_cast<size_t>(RepcdExternalVariables::VREF);
        static constexpr auto QREF    = static_cast<size_t>(RepcdExternalVariables::QREF);
        static constexpr auto QPRATIO = static_cast<size_t>(RepcdExternalVariables::QPRATIO);
        static constexpr auto PREF    = static_cast<size_t>(RepcdExternalVariables::PREF);
        static constexpr auto FREQREF = static_cast<size_t>(RepcdExternalVariables::FREQREF);
        static constexpr auto QREF1   = static_cast<size_t>(RepcdExternalVariables::QREF1);
        static constexpr auto QREF2   = static_cast<size_t>(RepcdExternalVariables::QREF2);
        static constexpr auto QREF3   = static_cast<size_t>(RepcdExternalVariables::QREF3);
        static constexpr auto QREF4   = static_cast<size_t>(RepcdExternalVariables::QREF4);
        static constexpr auto QREF5   = static_cast<size_t>(RepcdExternalVariables::QREF5);
        static constexpr auto QREF6   = static_cast<size_t>(RepcdExternalVariables::QREF6);
        static constexpr auto PREF1   = static_cast<size_t>(RepcdExternalVariables::PREF1);
        static constexpr auto PREF2   = static_cast<size_t>(RepcdExternalVariables::PREF2);
        static constexpr auto PREF3   = static_cast<size_t>(RepcdExternalVariables::PREF3);
        static constexpr auto PREF4   = static_cast<size_t>(RepcdExternalVariables::PREF4);
        static constexpr auto PREF5   = static_cast<size_t>(RepcdExternalVariables::PREF5);
        static constexpr auto PREF6   = static_cast<size_t>(RepcdExternalVariables::PREF6);
        static constexpr auto VR      = static_cast<size_t>(RepcdExternalVariables::VR);
        static constexpr auto VI      = static_cast<size_t>(RepcdExternalVariables::VI);

      public:
        static constexpr const auto& manifest = REPCD_MANIFEST;

        explicit Repcd(const ModelDataT& data);
        ~Repcd() override;

        int  allocate() override final;
        int  initialize() override final;
        int  tagDifferentiable() override final;
        int  setIndices() override final;
        void gather() override final;
        int  evaluateResidual() override final;
        int  evaluateJacobian() override final;

        Model::ConfigurationChecks verify() const override final;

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
            const ScalarT* w,
            ScalarT*       f);

      private:
        void initializeParameters(const ModelDataT& data);
        void initializeMonitor();
        void setDerivedParameters();

        RealT qo1_{ZERO<RealT>};
        RealT qo2_{ZERO<RealT>};
        RealT qo3_{ZERO<RealT>};
        RealT qo4_{ZERO<RealT>};
        RealT qo5_{ZERO<RealT>};
        RealT qo6_{ZERO<RealT>};
        RealT po1_{ZERO<RealT>};
        RealT po2_{ZERO<RealT>};
        RealT po3_{ZERO<RealT>};
        RealT po4_{ZERO<RealT>};
        RealT po5_{ZERO<RealT>};
        RealT po6_{ZERO<RealT>};
        RealT ir_{ZERO<RealT>};
        RealT ii_{ZERO<RealT>};
        RealT p_{ZERO<RealT>};
        RealT q_{ZERO<RealT>};
        RealT freq_{ONE<RealT>};
        RealT vaux_{ZERO<RealT>};
        RealT qaux_{ZERO<RealT>};
        RealT paux_{ZERO<RealT>};
        RealT vref_{ZERO<RealT>};
        RealT qref_{ZERO<RealT>};
        RealT qpratio_{ZERO<RealT>};
        RealT pref_{ZERO<RealT>};
        RealT freqref_{ZERO<RealT>};
        RealT qref1_{ZERO<RealT>};
        RealT qref2_{ZERO<RealT>};
        RealT qref3_{ZERO<RealT>};
        RealT qref4_{ZERO<RealT>};
        RealT qref5_{ZERO<RealT>};
        RealT qref6_{ZERO<RealT>};
        RealT pref1_{ZERO<RealT>};
        RealT pref2_{ZERO<RealT>};
        RealT pref3_{ZERO<RealT>};
        RealT pref4_{ZERO<RealT>};
        RealT pref5_{ZERO<RealT>};
        RealT pref6_{ZERO<RealT>};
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

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
