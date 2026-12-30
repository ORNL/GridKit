/**
 * @file Repce.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the REPCE controller model.
 */

#pragma once

#include <array>
#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REPCE/RepceData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Internal variables of a `Repce`.
      enum class RepceInternalVariables : size_t
      {
        VMEAS, ///< \f$V^\mathrm{meas}\f$ Filtered compensated voltage
        QMEAS, ///< \f$Q^\mathrm{meas}\f$ Filtered reactive power (component base)
        XPIQ,  ///< \f$x_Q^\mathrm{PI}\f$ Reactive-loop integrator (component base)
        QLAG,  ///< \f$Q^\mathrm{lag}\f$ Reactive command (component base)
        PMEAS, ///< \f$P^\mathrm{meas}\f$ Filtered active power (component base)
        XPIP,  ///< \f$x_P^\mathrm{PI}\f$ Active-loop integrator (component base)
        PLAG,  ///< \f$P^\mathrm{lag}\f$ Active-power command (component base)
        VREG,  ///< \f$V_\mathrm{reg}\f$ Filtered regulated-bus voltage
        QCOMP, ///< \f$Q_\mathrm{comp}\f$ Reactive droop voltage
        FMEAS, ///< \f$f^\mathrm{meas}\f$ Filtered frequency
        PRL,   ///< \f$P_\mathrm{plant}^\mathrm{rl}\f$ Rate-limited plant active-power reference (component base)
        QRL,   ///< \f$Q_\mathrm{ref}^\mathrm{rl}\f$ Rate-limited reactive-power reference (component base)
        XPIQV, ///< \f$x_{QV}^\mathrm{PI}\f$ Voltage PI integrator (component base)
        QT4,   ///< \f$Q_{\mathrm{t}4}\f$ Reactive-power setpoint of the voltage PI (component base)
        PPFR,  ///< \f$P_\mathrm{pfr}\f$ Primary frequency response (component base)
        PSFR,  ///< \f$P_\mathrm{sfr}\f$ Secondary frequency response (component base)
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
        PSUM,  ///< \f$P_\Sigma\f$ Active-power setpoint (component base)
        QSET,  ///< \f$Q^\mathrm{set}\f$ Reactive-power setpoint (component base)
        EQ,    ///< \f$e_Q^\mathrm{lim}\f$ Error of the reactive loop (component base)
      };

      /// External variables of a `Repce`.
      enum class RepceExternalVariables : size_t
      {
        IR,      ///< \f$I_r\f$ Branch current, real component on system base
        II,      ///< \f$I_i\f$ Branch current, imaginary component on system base
        P,       ///< \f$P\f$ Branch active power on system base
        Q,       ///< \f$Q\f$ Branch reactive power on system base
        FREQ,    ///< \f$f\f$ Bus frequency
        VAUX,    ///< \f$V^\mathrm{aux}\f$ Auxiliary voltage signal
        QAUX,    ///< \f$Q^\mathrm{aux}\f$ Auxiliary reactive-power signal on system base
        PAUX,    ///< \f$P^\mathrm{aux}\f$ Auxiliary active-power signal on system base
        VREF,    ///< \f$V^\mathrm{ref}\f$ Voltage reference
        QREF,    ///< \f$Q^\mathrm{ref}\f$ Reactive-power reference on system base
        QPRATIO, ///< \f$\rho^\mathrm{ref}\f$ Ratio of reactive to active power
        PREF,    ///< \f$P_\mathrm{plant}^\mathrm{ref}\f$ Plant active-power reference on system base
        FREQREF, ///< \f$f^\mathrm{ref}\f$ Frequency reference
        QREF1,   ///< \f$Q_{\mathrm{ref},1}\f$ Reactive-command reference of device 1 on system base
        QREF2,   ///< \f$Q_{\mathrm{ref},2}\f$ Reactive-command reference of device 2 on system base
        QREF3,   ///< \f$Q_{\mathrm{ref},3}\f$ Reactive-command reference of device 3 on system base
        QREF4,   ///< \f$Q_{\mathrm{ref},4}\f$ Reactive-command reference of device 4 on system base
        QREF5,   ///< \f$Q_{\mathrm{ref},5}\f$ Reactive-command reference of device 5 on system base
        QREF6,   ///< \f$Q_{\mathrm{ref},6}\f$ Reactive-command reference of device 6 on system base
        PREF1,   ///< \f$P_{\mathrm{ref},1}\f$ Active-command reference of device 1 on system base
        PREF2,   ///< \f$P_{\mathrm{ref},2}\f$ Active-command reference of device 2 on system base
        PREF3,   ///< \f$P_{\mathrm{ref},3}\f$ Active-command reference of device 3 on system base
        PREF4,   ///< \f$P_{\mathrm{ref},4}\f$ Active-command reference of device 4 on system base
        PREF5,   ///< \f$P_{\mathrm{ref},5}\f$ Active-command reference of device 5 on system base
        PREF6,   ///< \f$P_{\mathrm{ref},6}\f$ Active-command reference of device 6 on system base
        VR,      ///< \f$V_r\f$ Terminal voltage, real component
        VI,      ///< \f$V_i\f$ Terminal voltage, imaginary component
      };

      enum class RepceCouplingTerms : size_t
      {
      };

      /**
       * @brief REPCE is the WECC renewable energy plant-control model REPC_E.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Repce : public Component<scalar_type, index_type>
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

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = typename RepceData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Repce, RepceData>;

        static constexpr auto VMEAS = static_cast<size_t>(RepceInternalVariables::VMEAS);
        static constexpr auto QMEAS = static_cast<size_t>(RepceInternalVariables::QMEAS);
        static constexpr auto XPIQ  = static_cast<size_t>(RepceInternalVariables::XPIQ);
        static constexpr auto QLAG  = static_cast<size_t>(RepceInternalVariables::QLAG);
        static constexpr auto PMEAS = static_cast<size_t>(RepceInternalVariables::PMEAS);
        static constexpr auto XPIP  = static_cast<size_t>(RepceInternalVariables::XPIP);
        static constexpr auto PLAG  = static_cast<size_t>(RepceInternalVariables::PLAG);
        static constexpr auto VREG  = static_cast<size_t>(RepceInternalVariables::VREG);
        static constexpr auto QCOMP = static_cast<size_t>(RepceInternalVariables::QCOMP);
        static constexpr auto FMEAS = static_cast<size_t>(RepceInternalVariables::FMEAS);
        static constexpr auto PRL   = static_cast<size_t>(RepceInternalVariables::PRL);
        static constexpr auto QRL   = static_cast<size_t>(RepceInternalVariables::QRL);
        static constexpr auto XPIQV = static_cast<size_t>(RepceInternalVariables::XPIQV);
        static constexpr auto QT4   = static_cast<size_t>(RepceInternalVariables::QT4);
        static constexpr auto PPFR  = static_cast<size_t>(RepceInternalVariables::PPFR);
        static constexpr auto PSFR  = static_cast<size_t>(RepceInternalVariables::PSFR);
        static constexpr auto QO1   = static_cast<size_t>(RepceInternalVariables::QO1);
        static constexpr auto QO2   = static_cast<size_t>(RepceInternalVariables::QO2);
        static constexpr auto QO3   = static_cast<size_t>(RepceInternalVariables::QO3);
        static constexpr auto QO4   = static_cast<size_t>(RepceInternalVariables::QO4);
        static constexpr auto QO5   = static_cast<size_t>(RepceInternalVariables::QO5);
        static constexpr auto QO6   = static_cast<size_t>(RepceInternalVariables::QO6);
        static constexpr auto PO1   = static_cast<size_t>(RepceInternalVariables::PO1);
        static constexpr auto PO2   = static_cast<size_t>(RepceInternalVariables::PO2);
        static constexpr auto PO3   = static_cast<size_t>(RepceInternalVariables::PO3);
        static constexpr auto PO4   = static_cast<size_t>(RepceInternalVariables::PO4);
        static constexpr auto PO5   = static_cast<size_t>(RepceInternalVariables::PO5);
        static constexpr auto PO6   = static_cast<size_t>(RepceInternalVariables::PO6);

        static constexpr size_t DEVICES = 6;

        /// Time constant of the rate-limited references
        static constexpr RealT REFERENCE_TIME = static_cast<RealT>(0.01);
        /// Limit of a voltage command to a device
        static constexpr RealT UNLIMITED      = static_cast<RealT>(1000.0);
        static constexpr auto  PSUM           = static_cast<size_t>(RepceInternalVariables::PSUM);
        static constexpr auto  QSET           = static_cast<size_t>(RepceInternalVariables::QSET);
        static constexpr auto  EQ             = static_cast<size_t>(RepceInternalVariables::EQ);

        static constexpr auto IR      = static_cast<size_t>(RepceExternalVariables::IR);
        static constexpr auto II      = static_cast<size_t>(RepceExternalVariables::II);
        static constexpr auto P       = static_cast<size_t>(RepceExternalVariables::P);
        static constexpr auto Q       = static_cast<size_t>(RepceExternalVariables::Q);
        static constexpr auto FREQ    = static_cast<size_t>(RepceExternalVariables::FREQ);
        static constexpr auto VAUX    = static_cast<size_t>(RepceExternalVariables::VAUX);
        static constexpr auto QAUX    = static_cast<size_t>(RepceExternalVariables::QAUX);
        static constexpr auto PAUX    = static_cast<size_t>(RepceExternalVariables::PAUX);
        static constexpr auto VREF    = static_cast<size_t>(RepceExternalVariables::VREF);
        static constexpr auto QREF    = static_cast<size_t>(RepceExternalVariables::QREF);
        static constexpr auto QPRATIO = static_cast<size_t>(RepceExternalVariables::QPRATIO);
        static constexpr auto PREF    = static_cast<size_t>(RepceExternalVariables::PREF);
        static constexpr auto FREQREF = static_cast<size_t>(RepceExternalVariables::FREQREF);
        static constexpr auto QREF1   = static_cast<size_t>(RepceExternalVariables::QREF1);
        static constexpr auto QREF2   = static_cast<size_t>(RepceExternalVariables::QREF2);
        static constexpr auto QREF3   = static_cast<size_t>(RepceExternalVariables::QREF3);
        static constexpr auto QREF4   = static_cast<size_t>(RepceExternalVariables::QREF4);
        static constexpr auto QREF5   = static_cast<size_t>(RepceExternalVariables::QREF5);
        static constexpr auto QREF6   = static_cast<size_t>(RepceExternalVariables::QREF6);
        static constexpr auto PREF1   = static_cast<size_t>(RepceExternalVariables::PREF1);
        static constexpr auto PREF2   = static_cast<size_t>(RepceExternalVariables::PREF2);
        static constexpr auto PREF3   = static_cast<size_t>(RepceExternalVariables::PREF3);
        static constexpr auto PREF4   = static_cast<size_t>(RepceExternalVariables::PREF4);
        static constexpr auto PREF5   = static_cast<size_t>(RepceExternalVariables::PREF5);
        static constexpr auto PREF6   = static_cast<size_t>(RepceExternalVariables::PREF6);
        static constexpr auto VR      = static_cast<size_t>(RepceExternalVariables::VR);
        static constexpr auto VI      = static_cast<size_t>(RepceExternalVariables::VI);

      public:
        static constexpr const auto& manifest = REPCE_MANIFEST;

        explicit Repce(const ModelDataT& data);
        ~Repce() override;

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

        __attribute__((always_inline)) inline void    evaluateDevice(size_t k, const ScalarT* y, const ScalarT* yp, const ScalarT* w, ScalarT* f) const;
        __attribute__((always_inline)) inline ScalarT magnitude(ScalarT vr, ScalarT vi) const;
        __attribute__((always_inline)) inline ScalarT compensatedVoltage(ScalarT vr, ScalarT vi, ScalarT ir, ScalarT ii) const;
        __attribute__((always_inline)) inline ScalarT controlledVoltage(ScalarT vmeas, ScalarT vreg, ScalarT qcomp) const;
        __attribute__((always_inline)) inline ScalarT voltageSetpoint(ScalarT vref, ScalarT vaux) const;
        __attribute__((always_inline)) inline ScalarT voltageError(ScalarT vsp, ScalarT vreg) const;
        __attribute__((always_inline)) inline ScalarT activeSetpoint(ScalarT prl, ScalarT paux, ScalarT ppfr, ScalarT psfr) const;
        __attribute__((always_inline)) inline ScalarT reactiveSetpoint(ScalarT qrl, ScalarT qpratio, ScalarT psum, ScalarT pmeas, ScalarT edv, ScalarT qt4) const;
        __attribute__((always_inline)) inline ScalarT activeError(ScalarT psum, ScalarT pmeas) const;
        __attribute__((always_inline)) inline ScalarT reactiveError(ScalarT vsp, ScalarT vctrl, ScalarT qset, ScalarT qmeas, ScalarT qaux) const;
        __attribute__((always_inline)) inline ScalarT primaryResponse(ScalarT live, ScalarT df) const;
        __attribute__((always_inline)) inline ScalarT secondaryResponse(ScalarT live, ScalarT df) const;
        __attribute__((always_inline)) inline ScalarT integral(ScalarT output, ScalarT x, ScalarT error, RealT rate, RealT gain, RealT lower, RealT upper) const;

        std::array<RealT, DEVICES> qok_{};
        std::array<RealT, DEVICES> pok_{};
        RealT                      ir_{ZERO<RealT>};
        RealT                      ii_{ZERO<RealT>};
        RealT                      p_{ZERO<RealT>};
        RealT                      q_{ZERO<RealT>};
        RealT                      freq_{ONE<RealT>};
        RealT                      vaux_{ZERO<RealT>};
        RealT                      qaux_{ZERO<RealT>};
        RealT                      paux_{ZERO<RealT>};
        RealT                      vref_{ZERO<RealT>};
        RealT                      qref_{ZERO<RealT>};
        RealT                      qpratio_{ZERO<RealT>};
        RealT                      pref_{ZERO<RealT>};
        RealT                      freqref_{ZERO<RealT>};
        std::array<RealT, DEVICES> qrefk_{};
        std::array<RealT, DEVICES> prefk_{};
        bool                       VcompFlag_{true};
        IdxT                       RefFlag_{1};
        bool                       Freqflag_{false};
        bool                       SFRflag_{false};
        bool                       Pefd_Flag_{true};
        bool                       Ffwrd_Flag_{false};
        bool                       Pfdbk_Flag_{false};
        IdxT                       MSSFlag_{0};
        bool                       QVFlag_{true};
        bool                       QVCntrlMode_{false};
        bool                       PFlimFlag_{false};
        bool                       Qffwrd_flag_{false};
        RealT                      Tfltr_{static_cast<RealT>(0.05)};
        RealT                      Tq_{static_cast<RealT>(0.05)};
        RealT                      Kpq_{ONE<RealT>};
        RealT                      Kiq_{static_cast<RealT>(0.5)};
        RealT                      Kpv_{ONE<RealT>};
        RealT                      Kiv_{static_cast<RealT>(0.5)};
        RealT                      Kdqdv_{static_cast<RealT>(10.0)};
        RealT                      Dbdqv_{ZERO<RealT>};
        RealT                      Kpqv_{ONE<RealT>};
        RealT                      Kiqv_{static_cast<RealT>(0.5)};
        RealT                      Eqvmax_{ONE<RealT>};
        RealT                      Eqvmin_{static_cast<RealT>(-1.0)};
        RealT                      Tqv_{static_cast<RealT>(0.05)};
        RealT                      Tfv_{static_cast<RealT>(0.1)};
        RealT                      Vfrz_{static_cast<RealT>(0.7)};
        RealT                      Rc_{ZERO<RealT>};
        RealT                      Xc_{ZERO<RealT>};
        RealT                      Kc_{static_cast<RealT>(0.02)};
        RealT                      dbd1v_{ZERO<RealT>};
        RealT                      dbd2v_{ZERO<RealT>};
        RealT                      Vemax_{ONE<RealT>};
        RealT                      Vemin_{static_cast<RealT>(-1.0)};
        RealT                      dbd1q_{ZERO<RealT>};
        RealT                      dbd2q_{ZERO<RealT>};
        RealT                      Qemax_{ONE<RealT>};
        RealT                      Qemin_{static_cast<RealT>(-1.0)};
        RealT                      Qmaxpom_{static_cast<RealT>(999.0)};
        RealT                      Qminpom_{static_cast<RealT>(-999.0)};
        RealT                      Qimax_{static_cast<RealT>(0.436)};
        RealT                      Qimin_{static_cast<RealT>(-0.436)};
        RealT                      Qmax_{static_cast<RealT>(0.436)};
        RealT                      Qmin_{static_cast<RealT>(-0.436)};
        RealT                      Qrmax_{static_cast<RealT>(99.0)};
        RealT                      Qrmin_{static_cast<RealT>(-99.0)};
        RealT                      Vmax_{static_cast<RealT>(1.1)};
        RealT                      Vmin_{static_cast<RealT>(0.9)};
        RealT                      Vrmax_{static_cast<RealT>(99.0)};
        RealT                      Vrmin_{static_cast<RealT>(-99.0)};
        RealT                      Kpg_{static_cast<RealT>(0.1)};
        RealT                      Kig_{static_cast<RealT>(0.05)};
        RealT                      Tp_{static_cast<RealT>(0.25)};
        RealT                      fdbd1_{static_cast<RealT>(-0.0006)};
        RealT                      fdbd2_{static_cast<RealT>(0.0006)};
        RealT                      fdbd3_{static_cast<RealT>(-0.0017)};
        RealT                      fdbd4_{static_cast<RealT>(0.0017)};
        RealT                      femax_{static_cast<RealT>(99.0)};
        RealT                      femin_{static_cast<RealT>(-99.0)};
        RealT                      Pmax_{ONE<RealT>};
        RealT                      Pmin_{ZERO<RealT>};
        RealT                      Tlag_{static_cast<RealT>(0.1)};
        RealT                      Ddn_{static_cast<RealT>(20.0)};
        RealT                      Dup_{ZERO<RealT>};
        RealT                      Ddn1_{static_cast<RealT>(30.0)};
        RealT                      Dup1_{ZERO<RealT>};
        RealT                      Tpfr_{ZERO<RealT>};
        RealT                      Tsfr_{ZERO<RealT>};
        RealT                      Vrefmax_{static_cast<RealT>(1.1)};
        RealT                      Vrefmin_{static_cast<RealT>(0.9)};
        RealT                      Qrefmax_{static_cast<RealT>(0.436)};
        RealT                      Qrefmin_{static_cast<RealT>(-0.436)};
        RealT                      dqrefmax_{static_cast<RealT>(99.0)};
        RealT                      dqrefmin_{static_cast<RealT>(-99.0)};
        RealT                      dprmax_{static_cast<RealT>(99.0)};
        RealT                      dprmin_{static_cast<RealT>(-99.0)};
        RealT                      Prefmax_{ONE<RealT>};
        RealT                      Prefmin_{static_cast<RealT>(-1.0)};
        RealT                      pfmax_{static_cast<RealT>(0.9)};
        RealT                      pfmin_{static_cast<RealT>(0.9)};
        RealT                      Prmax_{static_cast<RealT>(99.0)};
        RealT                      Prmin_{static_cast<RealT>(-99.0)};
        RealT                      PImax_{ONE<RealT>};
        RealT                      PImin_{static_cast<RealT>(-1.0)};
        RealT                      Rloss_{ZERO<RealT>};
        RealT                      Xloss_{ZERO<RealT>};
        RealT                      Tc_{static_cast<RealT>(0.05)};
        RealT                      Tfrz_{ZERO<RealT>};
        RealT                      Tfrq_{static_cast<RealT>(0.05)};
        RealT                      Vfreq_{static_cast<RealT>(0.3)};
        RealT                      dfmax_{static_cast<RealT>(99.0)};
        RealT                      dfmin_{static_cast<RealT>(-99.0)};
        RealT                      dfmax1_{static_cast<RealT>(99.0)};
        RealT                      dfmin1_{static_cast<RealT>(-99.0)};
        RealT                      MVABase_{static_cast<RealT>(100.0)};
        RealT                      frmax_{static_cast<RealT>(99.0)};
        RealT                      frmin_{static_cast<RealT>(-99.0)};
        RealT                      Vfrzhigh_{static_cast<RealT>(1.3)};
        std::array<RealT, DEVICES> MVABasek_{100.0};
        std::array<RealT, DEVICES> Kzk_{1.0};
        std::array<RealT, DEVICES> Tzk_{0.05, 0.05, 0.05, 0.05, 0.05, 0.05};
        std::array<RealT, DEVICES> Pmaxk_{1.0, 1.0, 1.0, 1.0, 1.0, 1.0};
        std::array<RealT, DEVICES> Pmink_{};
        std::array<RealT, DEVICES> Kwk_{1.0};
        std::array<RealT, DEVICES> Twk_{0.05, 0.05, 0.05, 0.05, 0.05, 0.05};
        std::array<RealT, DEVICES> Qmaxk_{0.436, 0.436, 0.436, 0.436, 0.436, 0.436};
        std::array<RealT, DEVICES> Qmink_{-0.436, -0.436, -0.436, -0.436, -0.436, -0.436};

        /// Derived from the parameters and the initial operating point
        RealT                      comp_on_{ZERO<RealT>};
        RealT                      q_on_{ZERO<RealT>};
        RealT                      v_on_{ZERO<RealT>};
        RealT                      pf_on_{ZERO<RealT>};
        RealT                      vq_on_{ZERO<RealT>};
        RealT                      pi_on_{ZERO<RealT>};
        RealT                      freq_on_{ZERO<RealT>};
        RealT                      sfr_on_{ZERO<RealT>};
        RealT                      pe_on_{ZERO<RealT>};
        RealT                      ff_on_{ZERO<RealT>};
        RealT                      fb_on_{ZERO<RealT>};
        RealT                      qv_on_{ZERO<RealT>};
        RealT                      qf_on_{ZERO<RealT>};
        RealT                      sumq_on_{ZERO<RealT>};
        RealT                      sump_on_{ZERO<RealT>};
        RealT                      Kp_{ZERO<RealT>};
        RealT                      Ki_{ZERO<RealT>};
        RealT                      dbd1_{ZERO<RealT>};
        RealT                      dbd2_{ZERO<RealT>};
        RealT                      emin_{ZERO<RealT>};
        RealT                      emax_{ZERO<RealT>};
        RealT                      LXmin_{ZERO<RealT>};
        RealT                      LXmax_{ZERO<RealT>};
        RealT                      LXImin_{ZERO<RealT>};
        RealT                      LXImax_{ZERO<RealT>};
        RealT                      RXmin_{ZERO<RealT>};
        RealT                      RXmax_{ZERO<RealT>};
        RealT                      LPImin_{ZERO<RealT>};
        RealT                      LPImax_{ZERO<RealT>};
        RealT                      Lpommin_{ZERO<RealT>};
        RealT                      Lpommax_{ZERO<RealT>};
        RealT                      rmin_{ZERO<RealT>};
        RealT                      rmax_{ZERO<RealT>};
        RealT                      rateq_{ZERO<RealT>};
        RealT                      gainq_{ZERO<RealT>};
        RealT                      rateqv_{ZERO<RealT>};
        RealT                      gainqv_{ZERO<RealT>};
        RealT                      ratep_{ZERO<RealT>};
        RealT                      gainp_{ZERO<RealT>};
        RealT                      Cq_{ZERO<RealT>};
        RealT                      W0_{ZERO<RealT>};
        RealT                      Qref0_{ZERO<RealT>};
        RealT                      Pref0_{ZERO<RealT>};
        std::array<RealT, DEVICES> Wq_{};
        std::array<RealT, DEVICES> Wp_{};
        std::array<RealT, DEVICES> Qlo_{};
        std::array<RealT, DEVICES> Qhi_{};
        std::array<RealT, DEVICES> Plo_{};
        std::array<RealT, DEVICES> Phi_{};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
