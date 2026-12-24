/**
 * @file RepcdData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the REPCD plant control model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Parameter keys for the REPCD plant control model.
      enum class RepcdParameters : size_t
      {
        VcompFlag,  ///< \f$s_\mathrm{comp}\f$ Voltage compensation selector
        RefFlag,    ///< \f$M_\mathrm{ref}\f$ Reactive-loop reference selector
        Freqflag,   ///< \f$s_\mathrm{freq}\f$ Active-power loop flag
        Pefd_Flag,  ///< \f$s_\mathrm{PE}\f$ Active-power feedback flag
        Ffwrd_Flag, ///< \f$s_\mathrm{FF}\f$ Active-power feedforward flag
        MSSFlag,    ///< \f$M_\mathrm{MSS}\f$ Shunt switching flag
        QVFlag,     ///< \f$s_\mathrm{QV}\f$ Reactive loop flag
        Tfltr,      ///< \f$T_\mathrm{fltr}\f$ Voltage and reactive-power filter time constant
        Kp,         ///< \f$K_\mathrm{p}\f$ Reactive-loop proportional gain
        Ki,         ///< \f$K_\mathrm{i}\f$ Reactive-loop integral gain
        Tft,        ///< \f$T_\mathrm{ft}\f$ Reactive-command lead time constant
        Tfv,        ///< \f$T_\mathrm{fv}\f$ Reactive-command lag time constant
        Vfrz,       ///< \f$V^\mathrm{frz}\f$ Voltage below which the control states are frozen
        Rc,         ///< \f$R_c\f$ Line-drop compensation resistance
        Xc,         ///< \f$X_c\f$ Line-drop compensation reactance
        Kc,         ///< \f$K_c\f$ Reactive droop gain
        emax,       ///< \f$e^{\max}\f$ Maximum reactive-loop error
        emin,       ///< \f$e^{\min}\f$ Minimum reactive-loop error
        dbd1,       ///< \f$D_\mathrm{bd1}\f$ Lower reactive-loop deadband threshold
        dbd2,       ///< \f$D_\mathrm{bd2}\f$ Upper reactive-loop deadband threshold
        Qvmax,      ///< \f$Q_v^{\max}\f$ Maximum reactive-loop output
        Qvmin,      ///< \f$Q_v^{\min}\f$ Minimum reactive-loop output
        Kpg,        ///< \f$K_\mathrm{pg}\f$ Active-loop proportional gain
        Kig,        ///< \f$K_\mathrm{ig}\f$ Active-loop integral gain
        Tp,         ///< \f$T_\mathrm{p}\f$ Active-power filter time constant
        fdbd1,      ///< \f$D_\mathrm{bd1}^f\f$ Lower frequency deadband threshold
        fdbd2,      ///< \f$D_\mathrm{bd2}^f\f$ Upper frequency deadband threshold
        femax,      ///< \f$e_P^{\max}\f$ Maximum active-loop error
        femin,      ///< \f$e_P^{\min}\f$ Minimum active-loop error
        Pmax,       ///< \f$P^{\max}\f$ Maximum active-power command
        Pmin,       ///< \f$P^{\min}\f$ Minimum active-power command
        Tlag,       ///< \f$T_\mathrm{lag}\f$ Active-power command lag time constant
        Ddn,        ///< \f$D_\mathrm{dn}\f$ Droop gain above the reference frequency
        Dup,        ///< \f$D_\mathrm{up}\f$ Droop gain below the reference frequency
        Vrefmax,    ///< \f$V_\mathrm{ref}^{\max}\f$ Maximum voltage reference
        Vrefmin,    ///< \f$V_\mathrm{ref}^{\min}\f$ Minimum voltage reference
        Qrefmax,    ///< \f$Q_\mathrm{ref}^{\max}\f$ Maximum reactive-power reference
        Qrefmin,    ///< \f$Q_\mathrm{ref}^{\min}\f$ Minimum reactive-power reference
        dqrefmax,   ///< \f$R_\mathrm{Qref}^{\max}\f$ Maximum rate of the reactive-power reference
        dqrefmin,   ///< \f$R_\mathrm{Qref}^{\min}\f$ Minimum rate of the reactive-power reference
        qvrmax,     ///< \f$R_\mathrm{Q}^{\max}\f$ Maximum rate of the reactive-power command
        qvrmin,     ///< \f$R_\mathrm{Q}^{\min}\f$ Minimum rate of the reactive-power command
        dprmax,     ///< \f$R_\mathrm{Pref}^{\max}\f$ Maximum rate of the plant active-power reference
        dprmin,     ///< \f$R_\mathrm{Pref}^{\min}\f$ Minimum rate of the plant active-power reference
        pfmax,      ///< \f$\mathrm{pf}^{\max}\f$ Smallest power factor at positive reactive power
        pfmin,      ///< \f$\mathrm{pf}^{\min}\f$ Smallest power factor at negative reactive power
        Prmax,      ///< \f$R_\mathrm{P}^{\max}\f$ Maximum rate of the active-power command
        Prmin,      ///< \f$R_\mathrm{P}^{\min}\f$ Minimum rate of the active-power command
        PImax,      ///< \f$P_\mathrm{PI}^{\max}\f$ Maximum active-loop output
        PImin,      ///< \f$P_\mathrm{PI}^{\min}\f$ Minimum active-loop output
        Tc,         ///< \f$T_\mathrm{c}\f$ Reactive droop time constant
        Tfrz,       ///< \f$T_\mathrm{frz}\f$ Release delay of the frozen states
        Tfrq,       ///< \f$T_\mathrm{frq}\f$ Frequency filter time constant
        Vfreq,      ///< \f$V^\mathrm{freq}\f$ Voltage below which the frequency error is zero
        dfmax,      ///< \f$\Delta f^{\max}\f$ Maximum frequency error
        dfmin,      ///< \f$\Delta f^{\min}\f$ Minimum frequency error
        MVABase,    ///< \f$S^\mathrm{base}\f$ Component power base
        frmax,      ///< \f$R_f^{\max}\f$ Maximum rate of the measured frequency
        frmin,      ///< \f$R_f^{\min}\f$ Minimum rate of the measured frequency
        Vfrzhigh,   ///< \f$V^\mathrm{frzh}\f$ Voltage above which the control states are frozen
        MVABase1,   ///< \f$S_{1}\f$ Power base of device 1
        Kz1,        ///< \f$K_{\mathrm{z},1}\f$ Active-command weight of device 1
        Tz1,        ///< \f$T_{\mathrm{z},1}\f$ Active-command lag time constant of device 1
        Pmax1,      ///< \f$P_{1}^{\max}\f$ Maximum active-power command of device 1
        Pmin1,      ///< \f$P_{1}^{\min}\f$ Minimum active-power command of device 1
        Kw1,        ///< \f$K_{\mathrm{w},1}\f$ Reactive-command weight of device 1
        Tw1,        ///< \f$T_{\mathrm{w},1}\f$ Reactive-command lag time constant of device 1
        Qmax1,      ///< \f$Q_{1}^{\max}\f$ Maximum reactive-power command of device 1
        Qmin1,      ///< \f$Q_{1}^{\min}\f$ Minimum reactive-power command of device 1
        MVABase2,   ///< \f$S_{2}\f$ Power base of device 2
        Kz2,        ///< \f$K_{\mathrm{z},2}\f$ Active-command weight of device 2
        Tz2,        ///< \f$T_{\mathrm{z},2}\f$ Active-command lag time constant of device 2
        Pmax2,      ///< \f$P_{2}^{\max}\f$ Maximum active-power command of device 2
        Pmin2,      ///< \f$P_{2}^{\min}\f$ Minimum active-power command of device 2
        Kw2,        ///< \f$K_{\mathrm{w},2}\f$ Reactive-command weight of device 2
        Tw2,        ///< \f$T_{\mathrm{w},2}\f$ Reactive-command lag time constant of device 2
        Qmax2,      ///< \f$Q_{2}^{\max}\f$ Maximum reactive-power command of device 2
        Qmin2,      ///< \f$Q_{2}^{\min}\f$ Minimum reactive-power command of device 2
        MVABase3,   ///< \f$S_{3}\f$ Power base of device 3
        Kz3,        ///< \f$K_{\mathrm{z},3}\f$ Active-command weight of device 3
        Tz3,        ///< \f$T_{\mathrm{z},3}\f$ Active-command lag time constant of device 3
        Pmax3,      ///< \f$P_{3}^{\max}\f$ Maximum active-power command of device 3
        Pmin3,      ///< \f$P_{3}^{\min}\f$ Minimum active-power command of device 3
        Kw3,        ///< \f$K_{\mathrm{w},3}\f$ Reactive-command weight of device 3
        Tw3,        ///< \f$T_{\mathrm{w},3}\f$ Reactive-command lag time constant of device 3
        Qmax3,      ///< \f$Q_{3}^{\max}\f$ Maximum reactive-power command of device 3
        Qmin3,      ///< \f$Q_{3}^{\min}\f$ Minimum reactive-power command of device 3
        MVABase4,   ///< \f$S_{4}\f$ Power base of device 4
        Kz4,        ///< \f$K_{\mathrm{z},4}\f$ Active-command weight of device 4
        Tz4,        ///< \f$T_{\mathrm{z},4}\f$ Active-command lag time constant of device 4
        Pmax4,      ///< \f$P_{4}^{\max}\f$ Maximum active-power command of device 4
        Pmin4,      ///< \f$P_{4}^{\min}\f$ Minimum active-power command of device 4
        Kw4,        ///< \f$K_{\mathrm{w},4}\f$ Reactive-command weight of device 4
        Tw4,        ///< \f$T_{\mathrm{w},4}\f$ Reactive-command lag time constant of device 4
        Qmax4,      ///< \f$Q_{4}^{\max}\f$ Maximum reactive-power command of device 4
        Qmin4,      ///< \f$Q_{4}^{\min}\f$ Minimum reactive-power command of device 4
        MVABase5,   ///< \f$S_{5}\f$ Power base of device 5
        Kz5,        ///< \f$K_{\mathrm{z},5}\f$ Active-command weight of device 5
        Tz5,        ///< \f$T_{\mathrm{z},5}\f$ Active-command lag time constant of device 5
        Pmax5,      ///< \f$P_{5}^{\max}\f$ Maximum active-power command of device 5
        Pmin5,      ///< \f$P_{5}^{\min}\f$ Minimum active-power command of device 5
        Kw5,        ///< \f$K_{\mathrm{w},5}\f$ Reactive-command weight of device 5
        Tw5,        ///< \f$T_{\mathrm{w},5}\f$ Reactive-command lag time constant of device 5
        Qmax5,      ///< \f$Q_{5}^{\max}\f$ Maximum reactive-power command of device 5
        Qmin5,      ///< \f$Q_{5}^{\min}\f$ Minimum reactive-power command of device 5
        MVABase6,   ///< \f$S_{6}\f$ Power base of device 6
        Kz6,        ///< \f$K_{\mathrm{z},6}\f$ Active-command weight of device 6
        Tz6,        ///< \f$T_{\mathrm{z},6}\f$ Active-command lag time constant of device 6
        Pmax6,      ///< \f$P_{6}^{\max}\f$ Maximum active-power command of device 6
        Pmin6,      ///< \f$P_{6}^{\min}\f$ Minimum active-power command of device 6
        Kw6,        ///< \f$K_{\mathrm{w},6}\f$ Reactive-command weight of device 6
        Tw6,        ///< \f$T_{\mathrm{w},6}\f$ Reactive-command lag time constant of device 6
        Qmax6,      ///< \f$Q_{6}^{\max}\f$ Maximum reactive-power command of device 6
        Qmin6,      ///< \f$Q_{6}^{\min}\f$ Minimum reactive-power command of device 6
      };

      /// Buses for the REPCD plant control model.
      enum class RepcdBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the REPCD plant control model.
      enum class RepcdSignalInputs : size_t
      {
        ir,      ///< Required branch current, real component signal ID
        ii,      ///< Required branch current, imaginary component signal ID
        p,       ///< Required branch active power signal ID
        q,       ///< Required branch reactive power signal ID
        freq,    ///< Optional bus frequency signal ID
        vaux,    ///< Optional auxiliary voltage signal signal ID
        qaux,    ///< Optional auxiliary reactive-power signal signal ID
        paux,    ///< Optional auxiliary active-power signal signal ID
        vref,    ///< Optional voltage reference signal ID
        qref,    ///< Optional reactive-power reference signal ID
        qpratio, ///< Optional ratio of reactive to active power signal ID
        pref,    ///< Optional plant active-power reference signal ID
        freqref, ///< Optional frequency reference signal ID
        qref1,   ///< Optional reactive-command reference of device 1 signal ID
        qref2,   ///< Optional reactive-command reference of device 2 signal ID
        qref3,   ///< Optional reactive-command reference of device 3 signal ID
        qref4,   ///< Optional reactive-command reference of device 4 signal ID
        qref5,   ///< Optional reactive-command reference of device 5 signal ID
        qref6,   ///< Optional reactive-command reference of device 6 signal ID
        pref1,   ///< Optional active-command reference of device 1 signal ID
        pref2,   ///< Optional active-command reference of device 2 signal ID
        pref3,   ///< Optional active-command reference of device 3 signal ID
        pref4,   ///< Optional active-command reference of device 4 signal ID
        pref5,   ///< Optional active-command reference of device 5 signal ID
        pref6,   ///< Optional active-command reference of device 6 signal ID
      };

      /// Signal outputs for the REPCD plant control model.
      enum class RepcdSignalOutputs : size_t
      {
        qo1, ///< Optional reactive-power command of device 1 signal ID
        qo2, ///< Optional reactive-power command of device 2 signal ID
        qo3, ///< Optional reactive-power command of device 3 signal ID
        qo4, ///< Optional reactive-power command of device 4 signal ID
        qo5, ///< Optional reactive-power command of device 5 signal ID
        qo6, ///< Optional reactive-power command of device 6 signal ID
        po1, ///< Optional active-power command of device 1 signal ID
        po2, ///< Optional active-power command of device 2 signal ID
        po3, ///< Optional active-power command of device 3 signal ID
        po4, ///< Optional active-power command of device 4 signal ID
        po5, ///< Optional active-power command of device 5 signal ID
        po6, ///< Optional active-power command of device 6 signal ID
      };

      /// Variables available through the monitor interface.
      enum class RepcdMonitorableVariables : size_t
      {
        qext,  ///< Plant reactive-power command (system base; voltage with $s_\mathrm{volt} = 1$)
        pext,  ///< Plant active-power command (system base)
        vmeas, ///< Filtered compensated voltage
        vreg,  ///< Filtered regulated-bus voltage
        qmeas, ///< Filtered reactive power (component base)
        pmeas, ///< Filtered active power (component base)
        fmeas, ///< Filtered frequency
        qo1,   ///< Reactive-power command of device 1 (system base)
        qo2,   ///< Reactive-power command of device 2 (system base)
        qo3,   ///< Reactive-power command of device 3 (system base)
        qo4,   ///< Reactive-power command of device 4 (system base)
        qo5,   ///< Reactive-power command of device 5 (system base)
        qo6,   ///< Reactive-power command of device 6 (system base)
        po1,   ///< Active-power command of device 1 (system base)
        po2,   ///< Active-power command of device 2 (system base)
        po3,   ///< Active-power command of device 3 (system base)
        po4,   ///< Active-power command of device 4 (system base)
        po5,   ///< Active-power command of device 5 (system base)
        po6,   ///< Active-power command of device 6 (system base)
      };

      /// Initial values for the REPCD plant control model.
      enum class RepcdInitialValues : size_t
      {
        qo1,     ///< Reactive-power command of device 1
        qo2,     ///< Reactive-power command of device 2
        qo3,     ///< Reactive-power command of device 3
        qo4,     ///< Reactive-power command of device 4
        qo5,     ///< Reactive-power command of device 5
        qo6,     ///< Reactive-power command of device 6
        po1,     ///< Active-power command of device 1
        po2,     ///< Active-power command of device 2
        po3,     ///< Active-power command of device 3
        po4,     ///< Active-power command of device 4
        po5,     ///< Active-power command of device 5
        po6,     ///< Active-power command of device 6
        ir,      ///< Branch current, real component
        ii,      ///< Branch current, imaginary component
        p,       ///< Branch active power
        q,       ///< Branch reactive power
        freq,    ///< Bus frequency
        vaux,    ///< Auxiliary voltage signal
        qaux,    ///< Auxiliary reactive-power signal
        paux,    ///< Auxiliary active-power signal
        vref,    ///< Voltage reference
        qref,    ///< Reactive-power reference
        qpratio, ///< Ratio of reactive to active power
        pref,    ///< Plant active-power reference
        freqref, ///< Frequency reference
        qref1,   ///< Reactive-command reference of device 1
        qref2,   ///< Reactive-command reference of device 2
        qref3,   ///< Reactive-command reference of device 3
        qref4,   ///< Reactive-command reference of device 4
        qref5,   ///< Reactive-command reference of device 5
        qref6,   ///< Reactive-command reference of device 6
        pref1,   ///< Active-command reference of device 1
        pref2,   ///< Active-command reference of device 2
        pref3,   ///< Active-command reference of device 3
        pref4,   ///< Active-command reference of device 4
        pref5,   ///< Active-command reference of device 5
        pref6,   ///< Active-command reference of device 6
      };

      /**
       * @brief Model data for REPCD: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Repcd
       */
      template <typename real_type, typename index_type>
      using RepcdData =
          ComponentData<real_type,
                        index_type,
                        RepcdParameters,
                        RepcdBuses,
                        RepcdSignalInputs,
                        RepcdSignalOutputs,
                        RepcdMonitorableVariables,
                        RepcdInitialValues>;

      /// Type of the manifest of the REPCD data
      using RepcdManifest = ComponentManifest<RepcdParameters,
                                              RepcdBuses,
                                              RepcdSignalInputs,
                                              RepcdSignalOutputs,
                                              RepcdMonitorableVariables,
                                              RepcdInitialValues>;

      /// Units, symbols and descriptions of the REPCD data
      inline constexpr RepcdManifest REPCD_MANIFEST{
          .class_name     = "Repcd",
          .description    = "Renewable energy plant control model for several devices with rate limits and power feedforward",
          .parameters     = {{
              {RepcdParameters::VcompFlag, "boolean", "s_\\mathrm{comp}", "Voltage compensation selector"},
              {RepcdParameters::RefFlag, "integer", "M_\\mathrm{ref}", "Reactive-loop reference selector"},
              {RepcdParameters::Freqflag, "boolean", "s_\\mathrm{freq}", "Active-power loop flag"},
              {RepcdParameters::Pefd_Flag, "boolean", "s_\\mathrm{PE}", "Active-power feedback flag"},
              {RepcdParameters::Ffwrd_Flag, "boolean", "s_\\mathrm{FF}", "Active-power feedforward flag"},
              {RepcdParameters::MSSFlag, "integer", "M_\\mathrm{MSS}", "Shunt switching flag"},
              {RepcdParameters::QVFlag, "boolean", "s_\\mathrm{QV}", "Reactive loop flag"},
              {RepcdParameters::Tfltr, "s", "T_\\mathrm{fltr}", "Voltage and reactive-power filter time constant"},
              {RepcdParameters::Kp, "p.u.", "K_\\mathrm{p}", "Reactive-loop proportional gain"},
              {RepcdParameters::Ki, "p.u./s", "K_\\mathrm{i}", "Reactive-loop integral gain"},
              {RepcdParameters::Tft, "s", "T_\\mathrm{ft}", "Reactive-command lead time constant"},
              {RepcdParameters::Tfv, "s", "T_\\mathrm{fv}", "Reactive-command lag time constant"},
              {RepcdParameters::Vfrz, "p.u.", "V^\\mathrm{frz}", "Voltage below which the control states are frozen"},
              {RepcdParameters::Rc, "p.u.", "R_c", "Line-drop compensation resistance"},
              {RepcdParameters::Xc, "p.u.", "X_c", "Line-drop compensation reactance"},
              {RepcdParameters::Kc, "p.u.", "K_c", "Reactive droop gain"},
              {RepcdParameters::emax, "p.u.", "e^{\\max}", "Maximum reactive-loop error"},
              {RepcdParameters::emin, "p.u.", "e^{\\min}", "Minimum reactive-loop error"},
              {RepcdParameters::dbd1, "p.u.", "D_\\mathrm{bd1}", "Lower reactive-loop deadband threshold"},
              {RepcdParameters::dbd2, "p.u.", "D_\\mathrm{bd2}", "Upper reactive-loop deadband threshold"},
              {RepcdParameters::Qvmax, "p.u.", "Q_v^{\\max}", "Maximum reactive-loop output"},
              {RepcdParameters::Qvmin, "p.u.", "Q_v^{\\min}", "Minimum reactive-loop output"},
              {RepcdParameters::Kpg, "p.u.", "K_\\mathrm{pg}", "Active-loop proportional gain"},
              {RepcdParameters::Kig, "p.u./s", "K_\\mathrm{ig}", "Active-loop integral gain"},
              {RepcdParameters::Tp, "s", "T_\\mathrm{p}", "Active-power filter time constant"},
              {RepcdParameters::fdbd1, "p.u.", "D_\\mathrm{bd1}^f", "Lower frequency deadband threshold"},
              {RepcdParameters::fdbd2, "p.u.", "D_\\mathrm{bd2}^f", "Upper frequency deadband threshold"},
              {RepcdParameters::femax, "p.u.", "e_P^{\\max}", "Maximum active-loop error"},
              {RepcdParameters::femin, "p.u.", "e_P^{\\min}", "Minimum active-loop error"},
              {RepcdParameters::Pmax, "p.u.", "P^{\\max}", "Maximum active-power command"},
              {RepcdParameters::Pmin, "p.u.", "P^{\\min}", "Minimum active-power command"},
              {RepcdParameters::Tlag, "s", "T_\\mathrm{lag}", "Active-power command lag time constant"},
              {RepcdParameters::Ddn, "p.u.", "D_\\mathrm{dn}", "Droop gain above the reference frequency"},
              {RepcdParameters::Dup, "p.u.", "D_\\mathrm{up}", "Droop gain below the reference frequency"},
              {RepcdParameters::Vrefmax, "p.u.", "V_\\mathrm{ref}^{\\max}", "Maximum voltage reference"},
              {RepcdParameters::Vrefmin, "p.u.", "V_\\mathrm{ref}^{\\min}", "Minimum voltage reference"},
              {RepcdParameters::Qrefmax, "p.u.", "Q_\\mathrm{ref}^{\\max}", "Maximum reactive-power reference"},
              {RepcdParameters::Qrefmin, "p.u.", "Q_\\mathrm{ref}^{\\min}", "Minimum reactive-power reference"},
              {RepcdParameters::dqrefmax, "p.u./s", "R_\\mathrm{Qref}^{\\max}", "Maximum rate of the reactive-power reference"},
              {RepcdParameters::dqrefmin, "p.u./s", "R_\\mathrm{Qref}^{\\min}", "Minimum rate of the reactive-power reference"},
              {RepcdParameters::qvrmax, "p.u./s", "R_\\mathrm{Q}^{\\max}", "Maximum rate of the reactive-power command"},
              {RepcdParameters::qvrmin, "p.u./s", "R_\\mathrm{Q}^{\\min}", "Minimum rate of the reactive-power command"},
              {RepcdParameters::dprmax, "p.u./s", "R_\\mathrm{Pref}^{\\max}", "Maximum rate of the plant active-power reference"},
              {RepcdParameters::dprmin, "p.u./s", "R_\\mathrm{Pref}^{\\min}", "Minimum rate of the plant active-power reference"},
              {RepcdParameters::pfmax, "p.u.", "\\mathrm{pf}^{\\max}", "Smallest power factor at positive reactive power"},
              {RepcdParameters::pfmin, "p.u.", "\\mathrm{pf}^{\\min}", "Smallest power factor at negative reactive power"},
              {RepcdParameters::Prmax, "p.u./s", "R_\\mathrm{P}^{\\max}", "Maximum rate of the active-power command"},
              {RepcdParameters::Prmin, "p.u./s", "R_\\mathrm{P}^{\\min}", "Minimum rate of the active-power command"},
              {RepcdParameters::PImax, "p.u.", "P_\\mathrm{PI}^{\\max}", "Maximum active-loop output"},
              {RepcdParameters::PImin, "p.u.", "P_\\mathrm{PI}^{\\min}", "Minimum active-loop output"},
              {RepcdParameters::Tc, "s", "T_\\mathrm{c}", "Reactive droop time constant"},
              {RepcdParameters::Tfrz, "s", "T_\\mathrm{frz}", "Release delay of the frozen states"},
              {RepcdParameters::Tfrq, "s", "T_\\mathrm{frq}", "Frequency filter time constant"},
              {RepcdParameters::Vfreq, "p.u.", "V^\\mathrm{freq}", "Voltage below which the frequency error is zero"},
              {RepcdParameters::dfmax, "p.u.", "\\Delta f^{\\max}", "Maximum frequency error"},
              {RepcdParameters::dfmin, "p.u.", "\\Delta f^{\\min}", "Minimum frequency error"},
              {RepcdParameters::MVABase, "MVA", "S^\\mathrm{base}", "Component power base"},
              {RepcdParameters::frmax, "p.u./s", "R_f^{\\max}", "Maximum rate of the measured frequency"},
              {RepcdParameters::frmin, "p.u./s", "R_f^{\\min}", "Minimum rate of the measured frequency"},
              {RepcdParameters::Vfrzhigh, "p.u.", "V^\\mathrm{frzh}", "Voltage above which the control states are frozen"},
              {RepcdParameters::MVABase1, "MVA", "S_{1}", "Power base of device 1"},
              {RepcdParameters::Kz1, "p.u.", "K_{\\mathrm{z},1}", "Active-command weight of device 1"},
              {RepcdParameters::Tz1, "s", "T_{\\mathrm{z},1}", "Active-command lag time constant of device 1"},
              {RepcdParameters::Pmax1, "p.u.", "P_{1}^{\\max}", "Maximum active-power command of device 1"},
              {RepcdParameters::Pmin1, "p.u.", "P_{1}^{\\min}", "Minimum active-power command of device 1"},
              {RepcdParameters::Kw1, "p.u.", "K_{\\mathrm{w},1}", "Reactive-command weight of device 1"},
              {RepcdParameters::Tw1, "s", "T_{\\mathrm{w},1}", "Reactive-command lag time constant of device 1"},
              {RepcdParameters::Qmax1, "p.u.", "Q_{1}^{\\max}", "Maximum reactive-power command of device 1"},
              {RepcdParameters::Qmin1, "p.u.", "Q_{1}^{\\min}", "Minimum reactive-power command of device 1"},
              {RepcdParameters::MVABase2, "MVA", "S_{2}", "Power base of device 2"},
              {RepcdParameters::Kz2, "p.u.", "K_{\\mathrm{z},2}", "Active-command weight of device 2"},
              {RepcdParameters::Tz2, "s", "T_{\\mathrm{z},2}", "Active-command lag time constant of device 2"},
              {RepcdParameters::Pmax2, "p.u.", "P_{2}^{\\max}", "Maximum active-power command of device 2"},
              {RepcdParameters::Pmin2, "p.u.", "P_{2}^{\\min}", "Minimum active-power command of device 2"},
              {RepcdParameters::Kw2, "p.u.", "K_{\\mathrm{w},2}", "Reactive-command weight of device 2"},
              {RepcdParameters::Tw2, "s", "T_{\\mathrm{w},2}", "Reactive-command lag time constant of device 2"},
              {RepcdParameters::Qmax2, "p.u.", "Q_{2}^{\\max}", "Maximum reactive-power command of device 2"},
              {RepcdParameters::Qmin2, "p.u.", "Q_{2}^{\\min}", "Minimum reactive-power command of device 2"},
              {RepcdParameters::MVABase3, "MVA", "S_{3}", "Power base of device 3"},
              {RepcdParameters::Kz3, "p.u.", "K_{\\mathrm{z},3}", "Active-command weight of device 3"},
              {RepcdParameters::Tz3, "s", "T_{\\mathrm{z},3}", "Active-command lag time constant of device 3"},
              {RepcdParameters::Pmax3, "p.u.", "P_{3}^{\\max}", "Maximum active-power command of device 3"},
              {RepcdParameters::Pmin3, "p.u.", "P_{3}^{\\min}", "Minimum active-power command of device 3"},
              {RepcdParameters::Kw3, "p.u.", "K_{\\mathrm{w},3}", "Reactive-command weight of device 3"},
              {RepcdParameters::Tw3, "s", "T_{\\mathrm{w},3}", "Reactive-command lag time constant of device 3"},
              {RepcdParameters::Qmax3, "p.u.", "Q_{3}^{\\max}", "Maximum reactive-power command of device 3"},
              {RepcdParameters::Qmin3, "p.u.", "Q_{3}^{\\min}", "Minimum reactive-power command of device 3"},
              {RepcdParameters::MVABase4, "MVA", "S_{4}", "Power base of device 4"},
              {RepcdParameters::Kz4, "p.u.", "K_{\\mathrm{z},4}", "Active-command weight of device 4"},
              {RepcdParameters::Tz4, "s", "T_{\\mathrm{z},4}", "Active-command lag time constant of device 4"},
              {RepcdParameters::Pmax4, "p.u.", "P_{4}^{\\max}", "Maximum active-power command of device 4"},
              {RepcdParameters::Pmin4, "p.u.", "P_{4}^{\\min}", "Minimum active-power command of device 4"},
              {RepcdParameters::Kw4, "p.u.", "K_{\\mathrm{w},4}", "Reactive-command weight of device 4"},
              {RepcdParameters::Tw4, "s", "T_{\\mathrm{w},4}", "Reactive-command lag time constant of device 4"},
              {RepcdParameters::Qmax4, "p.u.", "Q_{4}^{\\max}", "Maximum reactive-power command of device 4"},
              {RepcdParameters::Qmin4, "p.u.", "Q_{4}^{\\min}", "Minimum reactive-power command of device 4"},
              {RepcdParameters::MVABase5, "MVA", "S_{5}", "Power base of device 5"},
              {RepcdParameters::Kz5, "p.u.", "K_{\\mathrm{z},5}", "Active-command weight of device 5"},
              {RepcdParameters::Tz5, "s", "T_{\\mathrm{z},5}", "Active-command lag time constant of device 5"},
              {RepcdParameters::Pmax5, "p.u.", "P_{5}^{\\max}", "Maximum active-power command of device 5"},
              {RepcdParameters::Pmin5, "p.u.", "P_{5}^{\\min}", "Minimum active-power command of device 5"},
              {RepcdParameters::Kw5, "p.u.", "K_{\\mathrm{w},5}", "Reactive-command weight of device 5"},
              {RepcdParameters::Tw5, "s", "T_{\\mathrm{w},5}", "Reactive-command lag time constant of device 5"},
              {RepcdParameters::Qmax5, "p.u.", "Q_{5}^{\\max}", "Maximum reactive-power command of device 5"},
              {RepcdParameters::Qmin5, "p.u.", "Q_{5}^{\\min}", "Minimum reactive-power command of device 5"},
              {RepcdParameters::MVABase6, "MVA", "S_{6}", "Power base of device 6"},
              {RepcdParameters::Kz6, "p.u.", "K_{\\mathrm{z},6}", "Active-command weight of device 6"},
              {RepcdParameters::Tz6, "s", "T_{\\mathrm{z},6}", "Active-command lag time constant of device 6"},
              {RepcdParameters::Pmax6, "p.u.", "P_{6}^{\\max}", "Maximum active-power command of device 6"},
              {RepcdParameters::Pmin6, "p.u.", "P_{6}^{\\min}", "Minimum active-power command of device 6"},
              {RepcdParameters::Kw6, "p.u.", "K_{\\mathrm{w},6}", "Reactive-command weight of device 6"},
              {RepcdParameters::Tw6, "s", "T_{\\mathrm{w},6}", "Reactive-command lag time constant of device 6"},
              {RepcdParameters::Qmax6, "p.u.", "Q_{6}^{\\max}", "Maximum reactive-power command of device 6"},
              {RepcdParameters::Qmin6, "p.u.", "Q_{6}^{\\min}", "Minimum reactive-power command of device 6"},
          }},
          .buses          = {{
              {RepcdBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {RepcdSignalInputs::ir, "Branch current, real component, system base"},
              {RepcdSignalInputs::ii, "Branch current, imaginary component, system base"},
              {RepcdSignalInputs::p, "Branch active power, system base"},
              {RepcdSignalInputs::q, "Branch reactive power, system base"},
              {RepcdSignalInputs::freq, "Bus frequency"},
              {RepcdSignalInputs::vaux, "Auxiliary voltage signal"},
              {RepcdSignalInputs::qaux, "Auxiliary reactive-power signal, system base"},
              {RepcdSignalInputs::paux, "Auxiliary active-power signal, system base"},
              {RepcdSignalInputs::vref, "Voltage reference"},
              {RepcdSignalInputs::qref, "Reactive-power reference, system base"},
              {RepcdSignalInputs::qpratio, "Ratio of reactive to active power"},
              {RepcdSignalInputs::pref, "Plant active-power reference, system base"},
              {RepcdSignalInputs::freqref, "Frequency reference"},
              {RepcdSignalInputs::qref1, "Reactive-command reference of device 1"},
              {RepcdSignalInputs::qref2, "Reactive-command reference of device 2"},
              {RepcdSignalInputs::qref3, "Reactive-command reference of device 3"},
              {RepcdSignalInputs::qref4, "Reactive-command reference of device 4"},
              {RepcdSignalInputs::qref5, "Reactive-command reference of device 5"},
              {RepcdSignalInputs::qref6, "Reactive-command reference of device 6"},
              {RepcdSignalInputs::pref1, "Active-command reference of device 1"},
              {RepcdSignalInputs::pref2, "Active-command reference of device 2"},
              {RepcdSignalInputs::pref3, "Active-command reference of device 3"},
              {RepcdSignalInputs::pref4, "Active-command reference of device 4"},
              {RepcdSignalInputs::pref5, "Active-command reference of device 5"},
              {RepcdSignalInputs::pref6, "Active-command reference of device 6"},
          }},
          .outputs        = {{
              {RepcdSignalOutputs::qo1, "Reactive-power command of device 1"},
              {RepcdSignalOutputs::qo2, "Reactive-power command of device 2"},
              {RepcdSignalOutputs::qo3, "Reactive-power command of device 3"},
              {RepcdSignalOutputs::qo4, "Reactive-power command of device 4"},
              {RepcdSignalOutputs::qo5, "Reactive-power command of device 5"},
              {RepcdSignalOutputs::qo6, "Reactive-power command of device 6"},
              {RepcdSignalOutputs::po1, "Active-power command of device 1"},
              {RepcdSignalOutputs::po2, "Active-power command of device 2"},
              {RepcdSignalOutputs::po3, "Active-power command of device 3"},
              {RepcdSignalOutputs::po4, "Active-power command of device 4"},
              {RepcdSignalOutputs::po5, "Active-power command of device 5"},
              {RepcdSignalOutputs::po6, "Active-power command of device 6"},
          }},
          .monitors       = {{
              {RepcdMonitorableVariables::qext, "p.u.", "Plant reactive-power command, system base; voltage with $s_\\mathrm{volt} = 1$"},
              {RepcdMonitorableVariables::pext, "p.u.", "Plant active-power command, system base"},
              {RepcdMonitorableVariables::vmeas, "p.u.", "Filtered compensated voltage"},
              {RepcdMonitorableVariables::vreg, "p.u.", "Filtered regulated-bus voltage"},
              {RepcdMonitorableVariables::qmeas, "p.u.", "Filtered reactive power, component base"},
              {RepcdMonitorableVariables::pmeas, "p.u.", "Filtered active power, component base"},
              {RepcdMonitorableVariables::fmeas, "p.u.", "Filtered frequency"},
              {RepcdMonitorableVariables::qo1, "p.u.", "Reactive-power command of device 1, system base"},
              {RepcdMonitorableVariables::qo2, "p.u.", "Reactive-power command of device 2, system base"},
              {RepcdMonitorableVariables::qo3, "p.u.", "Reactive-power command of device 3, system base"},
              {RepcdMonitorableVariables::qo4, "p.u.", "Reactive-power command of device 4, system base"},
              {RepcdMonitorableVariables::qo5, "p.u.", "Reactive-power command of device 5, system base"},
              {RepcdMonitorableVariables::qo6, "p.u.", "Reactive-power command of device 6, system base"},
              {RepcdMonitorableVariables::po1, "p.u.", "Active-power command of device 1, system base"},
              {RepcdMonitorableVariables::po2, "p.u.", "Active-power command of device 2, system base"},
              {RepcdMonitorableVariables::po3, "p.u.", "Active-power command of device 3, system base"},
              {RepcdMonitorableVariables::po4, "p.u.", "Active-power command of device 4, system base"},
              {RepcdMonitorableVariables::po5, "p.u.", "Active-power command of device 5, system base"},
              {RepcdMonitorableVariables::po6, "p.u.", "Active-power command of device 6, system base"},
          }},
          .initial_values = {{
              {RepcdInitialValues::qo1, "p.u.", "Reactive-power command of device 1"},
              {RepcdInitialValues::qo2, "p.u.", "Reactive-power command of device 2"},
              {RepcdInitialValues::qo3, "p.u.", "Reactive-power command of device 3"},
              {RepcdInitialValues::qo4, "p.u.", "Reactive-power command of device 4"},
              {RepcdInitialValues::qo5, "p.u.", "Reactive-power command of device 5"},
              {RepcdInitialValues::qo6, "p.u.", "Reactive-power command of device 6"},
              {RepcdInitialValues::po1, "p.u.", "Active-power command of device 1"},
              {RepcdInitialValues::po2, "p.u.", "Active-power command of device 2"},
              {RepcdInitialValues::po3, "p.u.", "Active-power command of device 3"},
              {RepcdInitialValues::po4, "p.u.", "Active-power command of device 4"},
              {RepcdInitialValues::po5, "p.u.", "Active-power command of device 5"},
              {RepcdInitialValues::po6, "p.u.", "Active-power command of device 6"},
              {RepcdInitialValues::ir, "p.u.", "Branch current, real component"},
              {RepcdInitialValues::ii, "p.u.", "Branch current, imaginary component"},
              {RepcdInitialValues::p, "p.u.", "Branch active power"},
              {RepcdInitialValues::q, "p.u.", "Branch reactive power"},
              {RepcdInitialValues::freq, "p.u.", "Bus frequency"},
              {RepcdInitialValues::vaux, "p.u.", "Auxiliary voltage signal"},
              {RepcdInitialValues::qaux, "p.u.", "Auxiliary reactive-power signal"},
              {RepcdInitialValues::paux, "p.u.", "Auxiliary active-power signal"},
              {RepcdInitialValues::vref, "p.u.", "Voltage reference"},
              {RepcdInitialValues::qref, "p.u.", "Reactive-power reference"},
              {RepcdInitialValues::qpratio, "-", "Ratio of reactive to active power"},
              {RepcdInitialValues::pref, "p.u.", "Plant active-power reference"},
              {RepcdInitialValues::freqref, "p.u.", "Frequency reference"},
              {RepcdInitialValues::qref1, "p.u.", "Reactive-command reference of device 1"},
              {RepcdInitialValues::qref2, "p.u.", "Reactive-command reference of device 2"},
              {RepcdInitialValues::qref3, "p.u.", "Reactive-command reference of device 3"},
              {RepcdInitialValues::qref4, "p.u.", "Reactive-command reference of device 4"},
              {RepcdInitialValues::qref5, "p.u.", "Reactive-command reference of device 5"},
              {RepcdInitialValues::qref6, "p.u.", "Reactive-command reference of device 6"},
              {RepcdInitialValues::pref1, "p.u.", "Active-command reference of device 1"},
              {RepcdInitialValues::pref2, "p.u.", "Active-command reference of device 2"},
              {RepcdInitialValues::pref3, "p.u.", "Active-command reference of device 3"},
              {RepcdInitialValues::pref4, "p.u.", "Active-command reference of device 4"},
              {RepcdInitialValues::pref5, "p.u.", "Active-command reference of device 5"},
              {RepcdInitialValues::pref6, "p.u.", "Active-command reference of device 6"},
          }},
      };

      static_assert(REPCD_MANIFEST.complete());
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
