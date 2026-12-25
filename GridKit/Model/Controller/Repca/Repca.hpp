/**
 * @file Repca.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of a renewable energy plant control.
 */

#pragma once

#include <cstddef>
#include <tuple>

#include <GridKit/Constants.hpp>
#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/Parameter.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      /// Parameters of a `Repca`
      enum class RepcaParameters : size_t
      {
        mva,       ///< \f$S\f$ Three-phase device rating [MVA]
        VcompFlag, ///< \f$s_\mathrm{comp}\f$ Voltage-compensation selector
        RefFlag,   ///< \f$s_\mathrm{ref}\f$ Reactive-loop reference selector
        Freqflag,  ///< \f$s_\mathrm{freq}\f$ Active-power output selector
        Tfltr,     ///< \f$T_\mathrm{fltr}\f$ Voltage and reactive-power filter time constant [s]
        Vfrz,      ///< \f$V^\mathrm{frz}\f$ Reactive-power PI freeze-voltage threshold [p.u.]
        Rc,        ///< \f$R_c\f$ Line-drop compensation resistance [p.u.]
        Xc,        ///< \f$X_c\f$ Line-drop compensation reactance [p.u.]
        Kc,        ///< \f$K_c\f$ Reactive-current compensation gain [p.u.]
        dbdlow,    ///< \f$D_\mathrm{bd1}\f$ Lower reactive-loop deadband threshold [p.u.]
        dbdupper,  ///< \f$D_\mathrm{bd2}\f$ Upper reactive-loop deadband threshold [p.u.]
        emax,      ///< \f$e^{\max}\f$ Upper limit on the signed reactive-loop error [p.u.]
        emin,      ///< \f$e^{\min}\f$ Lower limit on the signed reactive-loop error [p.u.]
        Kp,        ///< \f$K_\mathrm{p}\f$ Reactive-power controller proportional gain [p.u.]
        Ki,        ///< \f$K_\mathrm{i}\f$ Reactive-power controller integral gain [p.u./s]
        Qmax,      ///< \f$Q^{\max}\f$ Maximum reactive-power command [p.u.]
        Qmin,      ///< \f$Q^{\min}\f$ Minimum reactive-power command [p.u.]
        Tft,       ///< \f$T_\mathrm{ft}\f$ Reactive-command lead time constant [s]
        Tfv,       ///< \f$T_\mathrm{fv}\f$ Reactive-command lag time constant [s]
        Tp,        ///< \f$T_\mathrm{p}\f$ Active-power measurement filter time constant [s]
        fdbd1,     ///< \f$D_\mathrm{bd1}^{f}\f$ Lower frequency-error deadband threshold [p.u.]
        fdbd2,     ///< \f$D_\mathrm{bd2}^{f}\f$ Upper frequency-error deadband threshold [p.u.]
        Ddn,       ///< \f$D_\mathrm{dn}\f$ Down-regulation gain for overfrequency [p.u.]
        Dup,       ///< \f$D_\mathrm{up}\f$ Up-regulation gain for underfrequency [p.u.]
        femax,     ///< \f$e_P^{\max}\f$ Upper limit on the signed active-power error [p.u.]
        femin,     ///< \f$e_P^{\min}\f$ Lower limit on the signed active-power error [p.u.]
        Kpg,       ///< \f$K_\mathrm{pg}\f$ Active-power controller proportional gain [p.u.]
        Kig,       ///< \f$K_\mathrm{ig}\f$ Active-power controller integral gain [p.u./s]
        Pmax,      ///< \f$P^{\max}\f$ Maximum active-power command [p.u.]
        Pmin,      ///< \f$P^{\min}\f$ Minimum active-power command [p.u.]
        Tlag,      ///< \f$T_\mathrm{lag}\f$ Active-power command lag time constant [s]
      };

      /// Inputs of a `Repca`, each in per unit
      enum class RepcaInputs : size_t
      {
        v,       ///< \f$V\f$ Regulated voltage
        p,       ///< \f$P\f$ Active power into the network
        q,       ///< \f$Q\f$ Reactive power into the network
        omega,   ///< \f$\omega\f$ Frequency
        vref,    ///< \f$V^\mathrm{ref}\f$ Voltage reference
        pref,    ///< \f$P^\mathrm{ref}\f$ Active-power reference
        qref,    ///< \f$Q^\mathrm{ref}\f$ Reactive-power reference
        freqref, ///< \f$f^\mathrm{ref}\f$ Frequency reference
      };

      /// Internal variables of a `Repca`, each in per unit on the device rating unless noted
      enum class RepcaInternalVariables : size_t
      {
        vmeas,  ///< \f$V^\mathrm{meas}\f$ Filtered regulated voltage
        qmeas,  ///< \f$Q^\mathrm{meas}\f$ Filtered reactive power
        xqpi,   ///< \f$x_Q^\mathrm{PI}\f$ Reactive-power PI state
        xqlag,  ///< \f$x_Q^\mathrm{lag}\f$ Reactive-command lead-lag state
        pmeas,  ///< \f$P^\mathrm{meas}\f$ Filtered active power
        xppi,   ///< \f$x_P^\mathrm{PI}\f$ Active-power PI state
        xplag,  ///< \f$x_P^\mathrm{lag}\f$ Active-command lag state
        vldc,   ///< \f$V^\mathrm{ldc}\f$ Line-drop compensated voltage magnitude
        vdroop, ///< \f$V^\mathrm{droop}\f$ Reactive-droop compensated voltage
        vctrl,  ///< \f$V^\mathrm{ctrl}\f$ Selected voltage measurement
        sfrz,   ///< \f$s_\mathrm{frz}\f$ Voltage-enable gate of the reactive-power PI
        erq,    ///< \f$e_\mathrm{RQ}\f$ Selected reactive-loop error
        erqdb,  ///< \f$e_\mathrm{RQ}^\mathrm{db}\f$ Deadbanded reactive-loop error
        erqlim, ///< \f$e_\mathrm{RQ}^\mathrm{lim}\f$ Limited reactive-loop error
        qpi,    ///< \f$Q^\mathrm{PI}\f$ Reactive-power PI output
        qext,   ///< \f$Q^\mathrm{ext}\f$ Reactive-power command
        ef,     ///< \f$e_f\f$ Frequency error after the deadband
        ep,     ///< \f$e_P\f$ Active-power control error
        eplim,  ///< \f$e_P^\mathrm{lim}\f$ Limited active-power control error
        ppi,    ///< \f$P^\mathrm{PI}\f$ Active-power PI output
        pext,   ///< \f$P^\mathrm{ext}\f$ Active-power command
      };

      /// Renewable energy plant control on its rating
      template <typename RealT>
      struct Repca
      {
        using Parameters        = RepcaParameters;
        using Inputs            = RepcaInputs;
        using InternalVariables = RepcaInternalVariables;

        RealT mva{100.0};
        bool  VcompFlag{true};
        bool  RefFlag{true};
        bool  Freqflag{false};
        RealT Tfltr{0.05};
        RealT Vfrz{0.7};
        RealT Rc{ZERO<RealT>};
        RealT Xc{ZERO<RealT>};
        RealT Kc{ONE<RealT>};
        RealT dbdlow{ZERO<RealT>};
        RealT dbdupper{ZERO<RealT>};
        RealT emax{ONE<RealT>};
        RealT emin{-ONE<RealT>};
        RealT Kp{10.0};
        RealT Ki{10.0};
        RealT Qmax{ONE<RealT>};
        RealT Qmin{-ONE<RealT>};
        RealT Tft{ZERO<RealT>};
        RealT Tfv{3.0};
        RealT Tp{ZERO<RealT>};
        RealT fdbd1{ZERO<RealT>};
        RealT fdbd2{ZERO<RealT>};
        RealT Ddn{20.0};
        RealT Dup{ZERO<RealT>};
        RealT femax{ONE<RealT>};
        RealT femin{-ONE<RealT>};
        RealT Kpg{10.0};
        RealT Kig{10.0};
        RealT Pmax{TWO<RealT>};
        RealT Pmin{ZERO<RealT>};
        RealT Tlag{3.0};

        static constexpr std::tuple PARAMETERS{Parameter{Parameters::mva, &Repca::mva},
                                               Parameter{Parameters::VcompFlag, &Repca::VcompFlag},
                                               Parameter{Parameters::RefFlag, &Repca::RefFlag},
                                               Parameter{Parameters::Freqflag, &Repca::Freqflag},
                                               Parameter{Parameters::Tfltr, &Repca::Tfltr},
                                               Parameter{Parameters::Vfrz, &Repca::Vfrz},
                                               Parameter{Parameters::Rc, &Repca::Rc},
                                               Parameter{Parameters::Xc, &Repca::Xc},
                                               Parameter{Parameters::Kc, &Repca::Kc},
                                               Parameter{Parameters::dbdlow, &Repca::dbdlow},
                                               Parameter{Parameters::dbdupper, &Repca::dbdupper},
                                               Parameter{Parameters::emax, &Repca::emax},
                                               Parameter{Parameters::emin, &Repca::emin},
                                               Parameter{Parameters::Kp, &Repca::Kp},
                                               Parameter{Parameters::Ki, &Repca::Ki},
                                               Parameter{Parameters::Qmax, &Repca::Qmax},
                                               Parameter{Parameters::Qmin, &Repca::Qmin},
                                               Parameter{Parameters::Tft, &Repca::Tft},
                                               Parameter{Parameters::Tfv, &Repca::Tfv},
                                               Parameter{Parameters::Tp, &Repca::Tp},
                                               Parameter{Parameters::fdbd1, &Repca::fdbd1},
                                               Parameter{Parameters::fdbd2, &Repca::fdbd2},
                                               Parameter{Parameters::Ddn, &Repca::Ddn},
                                               Parameter{Parameters::Dup, &Repca::Dup},
                                               Parameter{Parameters::femax, &Repca::femax},
                                               Parameter{Parameters::femin, &Repca::femin},
                                               Parameter{Parameters::Kpg, &Repca::Kpg},
                                               Parameter{Parameters::Kig, &Repca::Kig},
                                               Parameter{Parameters::Pmax, &Repca::Pmax},
                                               Parameter{Parameters::Pmin, &Repca::Pmin},
                                               Parameter{Parameters::Tlag, &Repca::Tlag}};

        static constexpr RealT TIME_CONSTANT_MINIMUM{1.0e-3}; ///< Floor of `Tfltr`, `Tfv`, `Tp` and `Tlag` [s]
        static constexpr RealT V_MINIMUM{0.01};               ///< Floor of the voltage that divides [p.u.]

        RealT vcomp_on{ZERO<RealT>};        ///< One with line-drop compensation
        RealT vcomp_off{ZERO<RealT>};       ///< One with reactive droop
        RealT ref_on{ZERO<RealT>};          ///< One with voltage control
        RealT ref_off{ZERO<RealT>};         ///< One with reactive-power control
        RealT freq_on{ZERO<RealT>};         ///< One if the active-power command is enabled
        RealT q_feedback_gain{ZERO<RealT>}; ///< Gain that tracks the limited output of the reactive-power PI
        RealT q_integral_gain{ZERO<RealT>}; ///< Integral gain of the reactive-power PI without a proportional gain
        RealT p_feedback_gain{ZERO<RealT>}; ///< Gain that tracks the limited output of the active-power PI
        RealT p_integral_gain{ZERO<RealT>}; ///< Integral gain of the active-power PI without a proportional gain

        void setDerivedParameters();

        void verify(ConfigurationChecks& checks) const;

        template <typename T>
        [[gnu::always_inline]] void internalResidual(const T* y, const T* yp, const T* u, T* f) const;

      protected:
        // Indices of the internal variables, in RepcaInternalVariables order
        enum : size_t
        {
          VMEAS  = static_cast<size_t>(InternalVariables::vmeas),
          QMEAS  = static_cast<size_t>(InternalVariables::qmeas),
          XQPI   = static_cast<size_t>(InternalVariables::xqpi),
          XQLAG  = static_cast<size_t>(InternalVariables::xqlag),
          PMEAS  = static_cast<size_t>(InternalVariables::pmeas),
          XPPI   = static_cast<size_t>(InternalVariables::xppi),
          XPLAG  = static_cast<size_t>(InternalVariables::xplag),
          VLDC   = static_cast<size_t>(InternalVariables::vldc),
          VDROOP = static_cast<size_t>(InternalVariables::vdroop),
          VCTRL  = static_cast<size_t>(InternalVariables::vctrl),
          SFRZ   = static_cast<size_t>(InternalVariables::sfrz),
          ERQ    = static_cast<size_t>(InternalVariables::erq),
          ERQDB  = static_cast<size_t>(InternalVariables::erqdb),
          ERQLIM = static_cast<size_t>(InternalVariables::erqlim),
          QPI    = static_cast<size_t>(InternalVariables::qpi),
          QEXT   = static_cast<size_t>(InternalVariables::qext),
          EF     = static_cast<size_t>(InternalVariables::ef),
          EP     = static_cast<size_t>(InternalVariables::ep),
          EPLIM  = static_cast<size_t>(InternalVariables::eplim),
          PPI    = static_cast<size_t>(InternalVariables::ppi),
          PEXT   = static_cast<size_t>(InternalVariables::pext),
        };

        // Indices of the inputs, in RepcaInputs order
        enum : size_t
        {
          V_IN    = static_cast<size_t>(Inputs::v),
          P_IN    = static_cast<size_t>(Inputs::p),
          Q_IN    = static_cast<size_t>(Inputs::q),
          OMEGA   = static_cast<size_t>(Inputs::omega),
          VREF    = static_cast<size_t>(Inputs::vref),
          PREF    = static_cast<size_t>(Inputs::pref),
          QREF    = static_cast<size_t>(Inputs::qref),
          FREQREF = static_cast<size_t>(Inputs::freqref),
        };

        template <typename T>
        [[gnu::always_inline]] static T droop(T error, RealT down, RealT up);
      };
    } // namespace Controller
  } // namespace Model
} // namespace GridKit
