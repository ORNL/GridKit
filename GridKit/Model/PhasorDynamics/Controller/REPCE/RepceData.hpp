/**
 * @file RepceData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the REPCE controller model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Parameter keys for the REPCE controller model.
      enum class RepceParameters : size_t
      {
        VcompFlag,   ///< \f$s_\mathrm{comp}\f$ Voltage compensation selector
        RefFlag,     ///< \f$M_\mathrm{ref}\f$ Reactive-loop reference selector
        Freqflag,    ///< \f$s_\mathrm{freq}\f$ Frequency response flag
        SFRflag,     ///< \f$s_\mathrm{sfr}\f$ Secondary frequency response flag
        Pefd_Flag,   ///< \f$s_\mathrm{PE}\f$ Active-power feedback flag
        Ffwrd_Flag,  ///< \f$s_\mathrm{FF}\f$ Active-power feedforward flag
        Pfdbk_Flag,  ///< \f$s_\mathrm{fb}\f$ Active power of the power-factor control
        MSSFlag,     ///< \f$M_\mathrm{MSS}\f$ Shunt switching flag
        QVFlag,      ///< \f$s_\mathrm{QV}\f$ Reactive loop flag
        QVCntrlMode, ///< \f$s_\mathrm{volt}\f$ Reactive command mode
        PFlimFlag,   ///< \f$s_\mathrm{pf}\f$ Reactive setpoint limit selector
        Qffwrd_flag, ///< \f$s_\mathrm{QF}\f$ Reactive-power feedforward flag
        Tfltr,       ///< \f$T_\mathrm{fltr}\f$ Voltage filter time constant
        Tq,          ///< \f$T_\mathrm{q}\f$ Reactive-power filter time constant
        Kpq,         ///< \f$K_\mathrm{pq}\f$ Reactive-loop proportional gain
        Kiq,         ///< \f$K_\mathrm{iq}\f$ Reactive-loop integral gain
        Kpv,         ///< \f$K_\mathrm{pv}\f$ Reactive-loop proportional gain
        Kiv,         ///< \f$K_\mathrm{iv}\f$ Reactive-loop integral gain
        Kdqdv,       ///< \f$K_\mathrm{dqdv}\f$ Voltage droop gain
        Dbdqv,       ///< \f$D_\mathrm{bd}^{qv}\f$ Voltage droop deadband
        Kpqv,        ///< \f$K_\mathrm{pqv}\f$ Proportional gain of the voltage PI
        Kiqv,        ///< \f$K_\mathrm{iqv}\f$ Integral gain of the voltage PI
        Eqvmax,      ///< \f$e_{QV}^{\max}\f$ Maximum error of the voltage PI
        Eqvmin,      ///< \f$e_{QV}^{\min}\f$ Minimum error of the voltage PI
        Tqv,         ///< \f$T_\mathrm{qv}\f$ Lag time constant of the voltage PI
        Tfv,         ///< \f$T_\mathrm{fv}\f$ Reactive-command lag time constant
        Vfrz,        ///< \f$V^\mathrm{frz}\f$ Voltage below which the control states freeze
        Rc,          ///< \f$R_c\f$ Line-drop compensation resistance
        Xc,          ///< \f$X_c\f$ Line-drop compensation reactance
        Kc,          ///< \f$K_c\f$ Reactive droop gain
        dbd1v,       ///< \f$D_\mathrm{bd1}^v\f$ Lower voltage deadband threshold
        dbd2v,       ///< \f$D_\mathrm{bd2}^v\f$ Upper voltage deadband threshold
        Vemax,       ///< \f$e_V^{\max}\f$ Maximum voltage error
        Vemin,       ///< \f$e_V^{\min}\f$ Minimum voltage error
        dbd1q,       ///< \f$D_\mathrm{bd1}^q\f$ Lower reactive-power deadband threshold
        dbd2q,       ///< \f$D_\mathrm{bd2}^q\f$ Upper reactive-power deadband threshold
        Qemax,       ///< \f$e_Q^{\max}\f$ Maximum reactive-power error
        Qemin,       ///< \f$e_Q^{\min}\f$ Minimum reactive-power error
        Qmaxpom,     ///< \f$Q_\mathrm{pom}^{\max}\f$ Maximum reactive-power setpoint
        Qminpom,     ///< \f$Q_\mathrm{pom}^{\min}\f$ Minimum reactive-power setpoint
        Qimax,       ///< \f$Q_\mathrm{PI}^{\max}\f$ Maximum reactive-loop output
        Qimin,       ///< \f$Q_\mathrm{PI}^{\min}\f$ Minimum reactive-loop output
        Qmax,        ///< \f$Q^{\max}\f$ Maximum reactive-power command
        Qmin,        ///< \f$Q^{\min}\f$ Minimum reactive-power command
        Qrmax,       ///< \f$R_\mathrm{Q}^{\max}\f$ Maximum rate of the reactive-power command
        Qrmin,       ///< \f$R_\mathrm{Q}^{\min}\f$ Minimum rate of the reactive-power command
        Vmax,        ///< \f$V^{\max}\f$ Maximum voltage command
        Vmin,        ///< \f$V^{\min}\f$ Minimum voltage command
        Vrmax,       ///< \f$R_\mathrm{V}^{\max}\f$ Maximum rate of the voltage command
        Vrmin,       ///< \f$R_\mathrm{V}^{\min}\f$ Minimum rate of the voltage command
        Kpg,         ///< \f$K_\mathrm{pg}\f$ Active-loop proportional gain
        Kig,         ///< \f$K_\mathrm{ig}\f$ Active-loop integral gain
        Tp,          ///< \f$T_\mathrm{p}\f$ Active-power filter time constant
        fdbd1,       ///< \f$D_\mathrm{bd1}^f\f$ Lower frequency deadband threshold
        fdbd2,       ///< \f$D_\mathrm{bd2}^f\f$ Upper frequency deadband threshold
        fdbd3,       ///< \f$D_\mathrm{bd3}^f\f$ Lower secondary frequency deadband threshold
        fdbd4,       ///< \f$D_\mathrm{bd4}^f\f$ Upper secondary frequency deadband threshold
        femax,       ///< \f$e_P^{\max}\f$ Maximum active-loop error
        femin,       ///< \f$e_P^{\min}\f$ Minimum active-loop error
        Pmax,        ///< \f$P^{\max}\f$ Maximum active-power command
        Pmin,        ///< \f$P^{\min}\f$ Minimum active-power command
        Tlag,        ///< \f$T_\mathrm{lag}\f$ Active-power command lag time constant
        Ddn,         ///< \f$D_\mathrm{dn}\f$ Droop gain above the reference frequency
        Dup,         ///< \f$D_\mathrm{up}\f$ Droop gain below the reference frequency
        Ddn1,        ///< \f$D_\mathrm{dn1}\f$ Secondary droop gain above the reference frequency
        Dup1,        ///< \f$D_\mathrm{up1}\f$ Secondary droop gain below the reference frequency
        Tpfr,        ///< \f$T_\mathrm{pfr}\f$ Primary frequency response time constant
        Tsfr,        ///< \f$T_\mathrm{sfr}\f$ Secondary frequency response time constant
        Vrefmax,     ///< \f$V_\mathrm{ref}^{\max}\f$ Maximum voltage reference
        Vrefmin,     ///< \f$V_\mathrm{ref}^{\min}\f$ Minimum voltage reference
        Qrefmax,     ///< \f$Q_\mathrm{ref}^{\max}\f$ Maximum reactive-power reference
        Qrefmin,     ///< \f$Q_\mathrm{ref}^{\min}\f$ Minimum reactive-power reference
        dqrefmax,    ///< \f$R_\mathrm{Qref}^{\max}\f$ Maximum rate of the reactive-power reference
        dqrefmin,    ///< \f$R_\mathrm{Qref}^{\min}\f$ Minimum rate of the reactive-power reference
        dprmax,      ///< \f$R_\mathrm{Pref}^{\max}\f$ Maximum rate of the plant active-power reference
        dprmin,      ///< \f$R_\mathrm{Pref}^{\min}\f$ Minimum rate of the plant active-power reference
        Prefmax,     ///< \f$P_\mathrm{ref}^{\max}\f$ Maximum active-power setpoint
        Prefmin,     ///< \f$P_\mathrm{ref}^{\min}\f$ Minimum active-power setpoint
        pfmax,       ///< \f$\mathrm{pf}^{\max}\f$ Smallest power factor at positive reactive power
        pfmin,       ///< \f$\mathrm{pf}^{\min}\f$ Smallest power factor at negative reactive power
        Prmax,       ///< \f$R_\mathrm{P}^{\max}\f$ Maximum rate of the active-power command
        Prmin,       ///< \f$R_\mathrm{P}^{\min}\f$ Minimum rate of the active-power command
        PImax,       ///< \f$P_\mathrm{PI}^{\max}\f$ Maximum active-loop output
        PImin,       ///< \f$P_\mathrm{PI}^{\min}\f$ Minimum active-loop output
        Rloss,       ///< \f$R_\mathrm{loss}\f$ Active loss coefficient
        Xloss,       ///< \f$X_\mathrm{loss}\f$ Reactive loss coefficient
        Tc,          ///< \f$T_\mathrm{c}\f$ Reactive droop time constant
        Tfrz,        ///< \f$T_\mathrm{frz}\f$ Release delay of the control states
        Tfrq,        ///< \f$T_\mathrm{frq}\f$ Frequency filter time constant
        Vfreq,       ///< \f$V^\mathrm{freq}\f$ Voltage below which the frequency error is zero
        dfmax,       ///< \f$\Delta f^{\max}\f$ Maximum frequency error
        dfmin,       ///< \f$\Delta f^{\min}\f$ Minimum frequency error
        dfmax1,      ///< \f$\Delta f_1^{\max}\f$ Maximum secondary frequency error
        dfmin1,      ///< \f$\Delta f_1^{\min}\f$ Minimum secondary frequency error
        MVABase,     ///< \f$S^\mathrm{base}\f$ Component power base
        frmax,       ///< \f$R_f^{\max}\f$ Maximum rate of the measured frequency
        frmin,       ///< \f$R_f^{\min}\f$ Minimum rate of the measured frequency
        Vfrzhigh,    ///< \f$V^\mathrm{frzh}\f$ Voltage above which the control states freeze
        MVABase1,    ///< \f$S_{1}\f$ Power base of device 1
        Kz1,         ///< \f$K_{\mathrm{z},1}\f$ Active-command weight of device 1
        Tz1,         ///< \f$T_{\mathrm{z},1}\f$ Active-command lag time constant of device 1
        Pmax1,       ///< \f$P_{1}^{\max}\f$ Maximum active-power command of device 1
        Pmin1,       ///< \f$P_{1}^{\min}\f$ Minimum active-power command of device 1
        Kw1,         ///< \f$K_{\mathrm{w},1}\f$ Reactive-command weight of device 1
        Tw1,         ///< \f$T_{\mathrm{w},1}\f$ Reactive-command lag time constant of device 1
        Qmax1,       ///< \f$Q_{1}^{\max}\f$ Maximum reactive-power command of device 1
        Qmin1,       ///< \f$Q_{1}^{\min}\f$ Minimum reactive-power command of device 1
        MVABase2,    ///< \f$S_{2}\f$ Power base of device 2
        Kz2,         ///< \f$K_{\mathrm{z},2}\f$ Active-command weight of device 2
        Tz2,         ///< \f$T_{\mathrm{z},2}\f$ Active-command lag time constant of device 2
        Pmax2,       ///< \f$P_{2}^{\max}\f$ Maximum active-power command of device 2
        Pmin2,       ///< \f$P_{2}^{\min}\f$ Minimum active-power command of device 2
        Kw2,         ///< \f$K_{\mathrm{w},2}\f$ Reactive-command weight of device 2
        Tw2,         ///< \f$T_{\mathrm{w},2}\f$ Reactive-command lag time constant of device 2
        Qmax2,       ///< \f$Q_{2}^{\max}\f$ Maximum reactive-power command of device 2
        Qmin2,       ///< \f$Q_{2}^{\min}\f$ Minimum reactive-power command of device 2
        MVABase3,    ///< \f$S_{3}\f$ Power base of device 3
        Kz3,         ///< \f$K_{\mathrm{z},3}\f$ Active-command weight of device 3
        Tz3,         ///< \f$T_{\mathrm{z},3}\f$ Active-command lag time constant of device 3
        Pmax3,       ///< \f$P_{3}^{\max}\f$ Maximum active-power command of device 3
        Pmin3,       ///< \f$P_{3}^{\min}\f$ Minimum active-power command of device 3
        Kw3,         ///< \f$K_{\mathrm{w},3}\f$ Reactive-command weight of device 3
        Tw3,         ///< \f$T_{\mathrm{w},3}\f$ Reactive-command lag time constant of device 3
        Qmax3,       ///< \f$Q_{3}^{\max}\f$ Maximum reactive-power command of device 3
        Qmin3,       ///< \f$Q_{3}^{\min}\f$ Minimum reactive-power command of device 3
        MVABase4,    ///< \f$S_{4}\f$ Power base of device 4
        Kz4,         ///< \f$K_{\mathrm{z},4}\f$ Active-command weight of device 4
        Tz4,         ///< \f$T_{\mathrm{z},4}\f$ Active-command lag time constant of device 4
        Pmax4,       ///< \f$P_{4}^{\max}\f$ Maximum active-power command of device 4
        Pmin4,       ///< \f$P_{4}^{\min}\f$ Minimum active-power command of device 4
        Kw4,         ///< \f$K_{\mathrm{w},4}\f$ Reactive-command weight of device 4
        Tw4,         ///< \f$T_{\mathrm{w},4}\f$ Reactive-command lag time constant of device 4
        Qmax4,       ///< \f$Q_{4}^{\max}\f$ Maximum reactive-power command of device 4
        Qmin4,       ///< \f$Q_{4}^{\min}\f$ Minimum reactive-power command of device 4
        MVABase5,    ///< \f$S_{5}\f$ Power base of device 5
        Kz5,         ///< \f$K_{\mathrm{z},5}\f$ Active-command weight of device 5
        Tz5,         ///< \f$T_{\mathrm{z},5}\f$ Active-command lag time constant of device 5
        Pmax5,       ///< \f$P_{5}^{\max}\f$ Maximum active-power command of device 5
        Pmin5,       ///< \f$P_{5}^{\min}\f$ Minimum active-power command of device 5
        Kw5,         ///< \f$K_{\mathrm{w},5}\f$ Reactive-command weight of device 5
        Tw5,         ///< \f$T_{\mathrm{w},5}\f$ Reactive-command lag time constant of device 5
        Qmax5,       ///< \f$Q_{5}^{\max}\f$ Maximum reactive-power command of device 5
        Qmin5,       ///< \f$Q_{5}^{\min}\f$ Minimum reactive-power command of device 5
        MVABase6,    ///< \f$S_{6}\f$ Power base of device 6
        Kz6,         ///< \f$K_{\mathrm{z},6}\f$ Active-command weight of device 6
        Tz6,         ///< \f$T_{\mathrm{z},6}\f$ Active-command lag time constant of device 6
        Pmax6,       ///< \f$P_{6}^{\max}\f$ Maximum active-power command of device 6
        Pmin6,       ///< \f$P_{6}^{\min}\f$ Minimum active-power command of device 6
        Kw6,         ///< \f$K_{\mathrm{w},6}\f$ Reactive-command weight of device 6
        Tw6,         ///< \f$T_{\mathrm{w},6}\f$ Reactive-command lag time constant of device 6
        Qmax6,       ///< \f$Q_{6}^{\max}\f$ Maximum reactive-power command of device 6
        Qmin6,       ///< \f$Q_{6}^{\min}\f$ Minimum reactive-power command of device 6
      };

      /// Range of `RepceParameters`, which exceeds the default range of the enumeration names.
      struct RepceParameterRange
      {
        static constexpr int min = 0;
        static constexpr int max = 152;
      };

      RepceParameterRange adl_magic_enum_define_range(RepceParameters);

      /// Buses for the REPCE controller model.
      enum class RepceBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the REPCE controller model.
      enum class RepceSignalInputs : size_t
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

      /// Signal outputs for the REPCE controller model.
      enum class RepceSignalOutputs : size_t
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
      enum class RepceMonitorableVariables : size_t
      {
        qext,  ///< Plant reactive-power command (system base)
        pext,  ///< Plant active-power command (system base)
        vmeas, ///< Filtered compensated voltage
        vreg,  ///< Filtered regulated-bus voltage
        qmeas, ///< Filtered reactive power (component base)
        pmeas, ///< Filtered active power (component base)
        fmeas, ///< Filtered frequency
        ppfr,  ///< Primary frequency response (component base)
        psfr,  ///< Secondary frequency response (component base)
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

      /// Initial values for the REPCE controller model.
      enum class RepceInitialValues : size_t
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
       * @brief Model data for REPCE: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Repce
       */
      template <typename real_type, typename index_type>
      using RepceData =
          ComponentData<real_type,
                        index_type,
                        RepceParameters,
                        RepceBuses,
                        RepceSignalInputs,
                        RepceSignalOutputs,
                        RepceMonitorableVariables,
                        RepceInitialValues>;

      /// Type of the manifest of the REPCE data
      using RepceManifest = ComponentManifest<RepceParameters,
                                              RepceBuses,
                                              RepceSignalInputs,
                                              RepceSignalOutputs,
                                              RepceMonitorableVariables,
                                              RepceInitialValues>;

      /// Units, symbols and descriptions of the REPCE data
      inline constexpr RepceManifest REPCE_MANIFEST{
          .class_name     = "Repce",
          .description    = "REPCE is the WECC renewable energy plant-control model REPC_E",
          .parameters     = {{
              {RepceParameters::VcompFlag, "boolean", "s_\\mathrm{comp}", "Voltage compensation selector"},
              {RepceParameters::RefFlag, "integer", "M_\\mathrm{ref}", "Reactive-loop reference selector"},
              {RepceParameters::Freqflag, "boolean", "s_\\mathrm{freq}", "Frequency response flag"},
              {RepceParameters::SFRflag, "boolean", "s_\\mathrm{sfr}", "Secondary frequency response flag"},
              {RepceParameters::Pefd_Flag, "boolean", "s_\\mathrm{PE}", "Active-power feedback flag"},
              {RepceParameters::Ffwrd_Flag, "boolean", "s_\\mathrm{FF}", "Active-power feedforward flag"},
              {RepceParameters::Pfdbk_Flag, "boolean", "s_\\mathrm{fb}", "Active power of the power-factor control"},
              {RepceParameters::MSSFlag, "integer", "M_\\mathrm{MSS}", "Shunt switching flag"},
              {RepceParameters::QVFlag, "boolean", "s_\\mathrm{QV}", "Reactive loop flag"},
              {RepceParameters::QVCntrlMode, "boolean", "s_\\mathrm{volt}", "Reactive command mode"},
              {RepceParameters::PFlimFlag, "boolean", "s_\\mathrm{pf}", "Reactive setpoint limit selector"},
              {RepceParameters::Qffwrd_flag, "boolean", "s_\\mathrm{QF}", "Reactive-power feedforward flag"},
              {RepceParameters::Tfltr, "s", "T_\\mathrm{fltr}", "Voltage filter time constant"},
              {RepceParameters::Tq, "s", "T_\\mathrm{q}", "Reactive-power filter time constant"},
              {RepceParameters::Kpq, "p.u.", "K_\\mathrm{pq}", "Reactive-loop proportional gain"},
              {RepceParameters::Kiq, "p.u./s", "K_\\mathrm{iq}", "Reactive-loop integral gain"},
              {RepceParameters::Kpv, "p.u.", "K_\\mathrm{pv}", "Reactive-loop proportional gain"},
              {RepceParameters::Kiv, "p.u./s", "K_\\mathrm{iv}", "Reactive-loop integral gain"},
              {RepceParameters::Kdqdv, "p.u.", "K_\\mathrm{dqdv}", "Voltage droop gain"},
              {RepceParameters::Dbdqv, "p.u.", "D_\\mathrm{bd}^{qv}", "Voltage droop deadband"},
              {RepceParameters::Kpqv, "p.u.", "K_\\mathrm{pqv}", "Proportional gain of the voltage PI"},
              {RepceParameters::Kiqv, "p.u./s", "K_\\mathrm{iqv}", "Integral gain of the voltage PI"},
              {RepceParameters::Eqvmax, "p.u.", "e_{QV}^{\\max}", "Maximum error of the voltage PI"},
              {RepceParameters::Eqvmin, "p.u.", "e_{QV}^{\\min}", "Minimum error of the voltage PI"},
              {RepceParameters::Tqv, "s", "T_\\mathrm{qv}", "Lag time constant of the voltage PI"},
              {RepceParameters::Tfv, "s", "T_\\mathrm{fv}", "Reactive-command lag time constant"},
              {RepceParameters::Vfrz, "p.u.", "V^\\mathrm{frz}", "Voltage below which the control states freeze"},
              {RepceParameters::Rc, "p.u.", "R_c", "Line-drop compensation resistance"},
              {RepceParameters::Xc, "p.u.", "X_c", "Line-drop compensation reactance"},
              {RepceParameters::Kc, "p.u.", "K_c", "Reactive droop gain"},
              {RepceParameters::dbd1v, "p.u.", "D_\\mathrm{bd1}^v", "Lower voltage deadband threshold"},
              {RepceParameters::dbd2v, "p.u.", "D_\\mathrm{bd2}^v", "Upper voltage deadband threshold"},
              {RepceParameters::Vemax, "p.u.", "e_V^{\\max}", "Maximum voltage error"},
              {RepceParameters::Vemin, "p.u.", "e_V^{\\min}", "Minimum voltage error"},
              {RepceParameters::dbd1q, "p.u.", "D_\\mathrm{bd1}^q", "Lower reactive-power deadband threshold"},
              {RepceParameters::dbd2q, "p.u.", "D_\\mathrm{bd2}^q", "Upper reactive-power deadband threshold"},
              {RepceParameters::Qemax, "p.u.", "e_Q^{\\max}", "Maximum reactive-power error"},
              {RepceParameters::Qemin, "p.u.", "e_Q^{\\min}", "Minimum reactive-power error"},
              {RepceParameters::Qmaxpom, "p.u.", "Q_\\mathrm{pom}^{\\max}", "Maximum reactive-power setpoint"},
              {RepceParameters::Qminpom, "p.u.", "Q_\\mathrm{pom}^{\\min}", "Minimum reactive-power setpoint"},
              {RepceParameters::Qimax, "p.u.", "Q_\\mathrm{PI}^{\\max}", "Maximum reactive-loop output"},
              {RepceParameters::Qimin, "p.u.", "Q_\\mathrm{PI}^{\\min}", "Minimum reactive-loop output"},
              {RepceParameters::Qmax, "p.u.", "Q^{\\max}", "Maximum reactive-power command"},
              {RepceParameters::Qmin, "p.u.", "Q^{\\min}", "Minimum reactive-power command"},
              {RepceParameters::Qrmax, "p.u./s", "R_\\mathrm{Q}^{\\max}", "Maximum rate of the reactive-power command"},
              {RepceParameters::Qrmin, "p.u./s", "R_\\mathrm{Q}^{\\min}", "Minimum rate of the reactive-power command"},
              {RepceParameters::Vmax, "p.u.", "V^{\\max}", "Maximum voltage command"},
              {RepceParameters::Vmin, "p.u.", "V^{\\min}", "Minimum voltage command"},
              {RepceParameters::Vrmax, "p.u./s", "R_\\mathrm{V}^{\\max}", "Maximum rate of the voltage command"},
              {RepceParameters::Vrmin, "p.u./s", "R_\\mathrm{V}^{\\min}", "Minimum rate of the voltage command"},
              {RepceParameters::Kpg, "p.u.", "K_\\mathrm{pg}", "Active-loop proportional gain"},
              {RepceParameters::Kig, "p.u./s", "K_\\mathrm{ig}", "Active-loop integral gain"},
              {RepceParameters::Tp, "s", "T_\\mathrm{p}", "Active-power filter time constant"},
              {RepceParameters::fdbd1, "p.u.", "D_\\mathrm{bd1}^f", "Lower frequency deadband threshold"},
              {RepceParameters::fdbd2, "p.u.", "D_\\mathrm{bd2}^f", "Upper frequency deadband threshold"},
              {RepceParameters::fdbd3, "p.u.", "D_\\mathrm{bd3}^f", "Lower secondary frequency deadband threshold"},
              {RepceParameters::fdbd4, "p.u.", "D_\\mathrm{bd4}^f", "Upper secondary frequency deadband threshold"},
              {RepceParameters::femax, "p.u.", "e_P^{\\max}", "Maximum active-loop error"},
              {RepceParameters::femin, "p.u.", "e_P^{\\min}", "Minimum active-loop error"},
              {RepceParameters::Pmax, "p.u.", "P^{\\max}", "Maximum active-power command"},
              {RepceParameters::Pmin, "p.u.", "P^{\\min}", "Minimum active-power command"},
              {RepceParameters::Tlag, "s", "T_\\mathrm{lag}", "Active-power command lag time constant"},
              {RepceParameters::Ddn, "p.u.", "D_\\mathrm{dn}", "Droop gain above the reference frequency"},
              {RepceParameters::Dup, "p.u.", "D_\\mathrm{up}", "Droop gain below the reference frequency"},
              {RepceParameters::Ddn1, "p.u.", "D_\\mathrm{dn1}", "Secondary droop gain above the reference frequency"},
              {RepceParameters::Dup1, "p.u.", "D_\\mathrm{up1}", "Secondary droop gain below the reference frequency"},
              {RepceParameters::Tpfr, "s", "T_\\mathrm{pfr}", "Primary frequency response time constant"},
              {RepceParameters::Tsfr, "s", "T_\\mathrm{sfr}", "Secondary frequency response time constant"},
              {RepceParameters::Vrefmax, "p.u.", "V_\\mathrm{ref}^{\\max}", "Maximum voltage reference"},
              {RepceParameters::Vrefmin, "p.u.", "V_\\mathrm{ref}^{\\min}", "Minimum voltage reference"},
              {RepceParameters::Qrefmax, "p.u.", "Q_\\mathrm{ref}^{\\max}", "Maximum reactive-power reference"},
              {RepceParameters::Qrefmin, "p.u.", "Q_\\mathrm{ref}^{\\min}", "Minimum reactive-power reference"},
              {RepceParameters::dqrefmax, "p.u./s", "R_\\mathrm{Qref}^{\\max}", "Maximum rate of the reactive-power reference"},
              {RepceParameters::dqrefmin, "p.u./s", "R_\\mathrm{Qref}^{\\min}", "Minimum rate of the reactive-power reference"},
              {RepceParameters::dprmax, "p.u./s", "R_\\mathrm{Pref}^{\\max}", "Maximum rate of the plant active-power reference"},
              {RepceParameters::dprmin, "p.u./s", "R_\\mathrm{Pref}^{\\min}", "Minimum rate of the plant active-power reference"},
              {RepceParameters::Prefmax, "p.u.", "P_\\mathrm{ref}^{\\max}", "Maximum active-power setpoint"},
              {RepceParameters::Prefmin, "p.u.", "P_\\mathrm{ref}^{\\min}", "Minimum active-power setpoint"},
              {RepceParameters::pfmax, "p.u.", "\\mathrm{pf}^{\\max}", "Smallest power factor at positive reactive power"},
              {RepceParameters::pfmin, "p.u.", "\\mathrm{pf}^{\\min}", "Smallest power factor at negative reactive power"},
              {RepceParameters::Prmax, "p.u./s", "R_\\mathrm{P}^{\\max}", "Maximum rate of the active-power command"},
              {RepceParameters::Prmin, "p.u./s", "R_\\mathrm{P}^{\\min}", "Minimum rate of the active-power command"},
              {RepceParameters::PImax, "p.u.", "P_\\mathrm{PI}^{\\max}", "Maximum active-loop output"},
              {RepceParameters::PImin, "p.u.", "P_\\mathrm{PI}^{\\min}", "Minimum active-loop output"},
              {RepceParameters::Rloss, "p.u.", "R_\\mathrm{loss}", "Active loss coefficient"},
              {RepceParameters::Xloss, "p.u.", "X_\\mathrm{loss}", "Reactive loss coefficient"},
              {RepceParameters::Tc, "s", "T_\\mathrm{c}", "Reactive droop time constant"},
              {RepceParameters::Tfrz, "s", "T_\\mathrm{frz}", "Release delay of the control states"},
              {RepceParameters::Tfrq, "s", "T_\\mathrm{frq}", "Frequency filter time constant"},
              {RepceParameters::Vfreq, "p.u.", "V^\\mathrm{freq}", "Voltage below which the frequency error is zero"},
              {RepceParameters::dfmax, "p.u.", "\\Delta f^{\\max}", "Maximum frequency error"},
              {RepceParameters::dfmin, "p.u.", "\\Delta f^{\\min}", "Minimum frequency error"},
              {RepceParameters::dfmax1, "p.u.", "\\Delta f_1^{\\max}", "Maximum secondary frequency error"},
              {RepceParameters::dfmin1, "p.u.", "\\Delta f_1^{\\min}", "Minimum secondary frequency error"},
              {RepceParameters::MVABase, "MVA", "S^\\mathrm{base}", "Component power base"},
              {RepceParameters::frmax, "p.u./s", "R_f^{\\max}", "Maximum rate of the measured frequency"},
              {RepceParameters::frmin, "p.u./s", "R_f^{\\min}", "Minimum rate of the measured frequency"},
              {RepceParameters::Vfrzhigh, "p.u.", "V^\\mathrm{frzh}", "Voltage above which the control states freeze"},
              {RepceParameters::MVABase1, "MVA", "S_{1}", "Power base of device 1"},
              {RepceParameters::Kz1, "p.u.", "K_{\\mathrm{z},1}", "Active-command weight of device 1"},
              {RepceParameters::Tz1, "s", "T_{\\mathrm{z},1}", "Active-command lag time constant of device 1"},
              {RepceParameters::Pmax1, "p.u.", "P_{1}^{\\max}", "Maximum active-power command of device 1"},
              {RepceParameters::Pmin1, "p.u.", "P_{1}^{\\min}", "Minimum active-power command of device 1"},
              {RepceParameters::Kw1, "p.u.", "K_{\\mathrm{w},1}", "Reactive-command weight of device 1"},
              {RepceParameters::Tw1, "s", "T_{\\mathrm{w},1}", "Reactive-command lag time constant of device 1"},
              {RepceParameters::Qmax1, "p.u.", "Q_{1}^{\\max}", "Maximum reactive-power command of device 1"},
              {RepceParameters::Qmin1, "p.u.", "Q_{1}^{\\min}", "Minimum reactive-power command of device 1"},
              {RepceParameters::MVABase2, "MVA", "S_{2}", "Power base of device 2"},
              {RepceParameters::Kz2, "p.u.", "K_{\\mathrm{z},2}", "Active-command weight of device 2"},
              {RepceParameters::Tz2, "s", "T_{\\mathrm{z},2}", "Active-command lag time constant of device 2"},
              {RepceParameters::Pmax2, "p.u.", "P_{2}^{\\max}", "Maximum active-power command of device 2"},
              {RepceParameters::Pmin2, "p.u.", "P_{2}^{\\min}", "Minimum active-power command of device 2"},
              {RepceParameters::Kw2, "p.u.", "K_{\\mathrm{w},2}", "Reactive-command weight of device 2"},
              {RepceParameters::Tw2, "s", "T_{\\mathrm{w},2}", "Reactive-command lag time constant of device 2"},
              {RepceParameters::Qmax2, "p.u.", "Q_{2}^{\\max}", "Maximum reactive-power command of device 2"},
              {RepceParameters::Qmin2, "p.u.", "Q_{2}^{\\min}", "Minimum reactive-power command of device 2"},
              {RepceParameters::MVABase3, "MVA", "S_{3}", "Power base of device 3"},
              {RepceParameters::Kz3, "p.u.", "K_{\\mathrm{z},3}", "Active-command weight of device 3"},
              {RepceParameters::Tz3, "s", "T_{\\mathrm{z},3}", "Active-command lag time constant of device 3"},
              {RepceParameters::Pmax3, "p.u.", "P_{3}^{\\max}", "Maximum active-power command of device 3"},
              {RepceParameters::Pmin3, "p.u.", "P_{3}^{\\min}", "Minimum active-power command of device 3"},
              {RepceParameters::Kw3, "p.u.", "K_{\\mathrm{w},3}", "Reactive-command weight of device 3"},
              {RepceParameters::Tw3, "s", "T_{\\mathrm{w},3}", "Reactive-command lag time constant of device 3"},
              {RepceParameters::Qmax3, "p.u.", "Q_{3}^{\\max}", "Maximum reactive-power command of device 3"},
              {RepceParameters::Qmin3, "p.u.", "Q_{3}^{\\min}", "Minimum reactive-power command of device 3"},
              {RepceParameters::MVABase4, "MVA", "S_{4}", "Power base of device 4"},
              {RepceParameters::Kz4, "p.u.", "K_{\\mathrm{z},4}", "Active-command weight of device 4"},
              {RepceParameters::Tz4, "s", "T_{\\mathrm{z},4}", "Active-command lag time constant of device 4"},
              {RepceParameters::Pmax4, "p.u.", "P_{4}^{\\max}", "Maximum active-power command of device 4"},
              {RepceParameters::Pmin4, "p.u.", "P_{4}^{\\min}", "Minimum active-power command of device 4"},
              {RepceParameters::Kw4, "p.u.", "K_{\\mathrm{w},4}", "Reactive-command weight of device 4"},
              {RepceParameters::Tw4, "s", "T_{\\mathrm{w},4}", "Reactive-command lag time constant of device 4"},
              {RepceParameters::Qmax4, "p.u.", "Q_{4}^{\\max}", "Maximum reactive-power command of device 4"},
              {RepceParameters::Qmin4, "p.u.", "Q_{4}^{\\min}", "Minimum reactive-power command of device 4"},
              {RepceParameters::MVABase5, "MVA", "S_{5}", "Power base of device 5"},
              {RepceParameters::Kz5, "p.u.", "K_{\\mathrm{z},5}", "Active-command weight of device 5"},
              {RepceParameters::Tz5, "s", "T_{\\mathrm{z},5}", "Active-command lag time constant of device 5"},
              {RepceParameters::Pmax5, "p.u.", "P_{5}^{\\max}", "Maximum active-power command of device 5"},
              {RepceParameters::Pmin5, "p.u.", "P_{5}^{\\min}", "Minimum active-power command of device 5"},
              {RepceParameters::Kw5, "p.u.", "K_{\\mathrm{w},5}", "Reactive-command weight of device 5"},
              {RepceParameters::Tw5, "s", "T_{\\mathrm{w},5}", "Reactive-command lag time constant of device 5"},
              {RepceParameters::Qmax5, "p.u.", "Q_{5}^{\\max}", "Maximum reactive-power command of device 5"},
              {RepceParameters::Qmin5, "p.u.", "Q_{5}^{\\min}", "Minimum reactive-power command of device 5"},
              {RepceParameters::MVABase6, "MVA", "S_{6}", "Power base of device 6"},
              {RepceParameters::Kz6, "p.u.", "K_{\\mathrm{z},6}", "Active-command weight of device 6"},
              {RepceParameters::Tz6, "s", "T_{\\mathrm{z},6}", "Active-command lag time constant of device 6"},
              {RepceParameters::Pmax6, "p.u.", "P_{6}^{\\max}", "Maximum active-power command of device 6"},
              {RepceParameters::Pmin6, "p.u.", "P_{6}^{\\min}", "Minimum active-power command of device 6"},
              {RepceParameters::Kw6, "p.u.", "K_{\\mathrm{w},6}", "Reactive-command weight of device 6"},
              {RepceParameters::Tw6, "s", "T_{\\mathrm{w},6}", "Reactive-command lag time constant of device 6"},
              {RepceParameters::Qmax6, "p.u.", "Q_{6}^{\\max}", "Maximum reactive-power command of device 6"},
              {RepceParameters::Qmin6, "p.u.", "Q_{6}^{\\min}", "Minimum reactive-power command of device 6"},
          }},
          .buses          = {{
              {RepceBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {RepceSignalInputs::ir, "Branch current, real component, system base"},
              {RepceSignalInputs::ii, "Branch current, imaginary component, system base"},
              {RepceSignalInputs::p, "Branch active power, system base"},
              {RepceSignalInputs::q, "Branch reactive power, system base"},
              {RepceSignalInputs::freq, "Bus frequency"},
              {RepceSignalInputs::vaux, "Auxiliary voltage signal"},
              {RepceSignalInputs::qaux, "Auxiliary reactive-power signal, system base"},
              {RepceSignalInputs::paux, "Auxiliary active-power signal, system base"},
              {RepceSignalInputs::vref, "Voltage reference"},
              {RepceSignalInputs::qref, "Reactive-power reference, system base"},
              {RepceSignalInputs::qpratio, "Ratio of reactive to active power"},
              {RepceSignalInputs::pref, "Plant active-power reference, system base"},
              {RepceSignalInputs::freqref, "Frequency reference"},
              {RepceSignalInputs::qref1, "Reactive-command reference of device 1, system base"},
              {RepceSignalInputs::qref2, "Reactive-command reference of device 2, system base"},
              {RepceSignalInputs::qref3, "Reactive-command reference of device 3, system base"},
              {RepceSignalInputs::qref4, "Reactive-command reference of device 4, system base"},
              {RepceSignalInputs::qref5, "Reactive-command reference of device 5, system base"},
              {RepceSignalInputs::qref6, "Reactive-command reference of device 6, system base"},
              {RepceSignalInputs::pref1, "Active-command reference of device 1, system base"},
              {RepceSignalInputs::pref2, "Active-command reference of device 2, system base"},
              {RepceSignalInputs::pref3, "Active-command reference of device 3, system base"},
              {RepceSignalInputs::pref4, "Active-command reference of device 4, system base"},
              {RepceSignalInputs::pref5, "Active-command reference of device 5, system base"},
              {RepceSignalInputs::pref6, "Active-command reference of device 6, system base"},
          }},
          .outputs        = {{
              {RepceSignalOutputs::qo1, "Reactive-power command of device 1"},
              {RepceSignalOutputs::qo2, "Reactive-power command of device 2"},
              {RepceSignalOutputs::qo3, "Reactive-power command of device 3"},
              {RepceSignalOutputs::qo4, "Reactive-power command of device 4"},
              {RepceSignalOutputs::qo5, "Reactive-power command of device 5"},
              {RepceSignalOutputs::qo6, "Reactive-power command of device 6"},
              {RepceSignalOutputs::po1, "Active-power command of device 1"},
              {RepceSignalOutputs::po2, "Active-power command of device 2"},
              {RepceSignalOutputs::po3, "Active-power command of device 3"},
              {RepceSignalOutputs::po4, "Active-power command of device 4"},
              {RepceSignalOutputs::po5, "Active-power command of device 5"},
              {RepceSignalOutputs::po6, "Active-power command of device 6"},
          }},
          .monitors       = {{
              {RepceMonitorableVariables::qext, "p.u.", "Plant reactive-power command, system base"},
              {RepceMonitorableVariables::pext, "p.u.", "Plant active-power command, system base"},
              {RepceMonitorableVariables::vmeas, "p.u.", "Filtered compensated voltage"},
              {RepceMonitorableVariables::vreg, "p.u.", "Filtered regulated-bus voltage"},
              {RepceMonitorableVariables::qmeas, "p.u.", "Filtered reactive power, component base"},
              {RepceMonitorableVariables::pmeas, "p.u.", "Filtered active power, component base"},
              {RepceMonitorableVariables::fmeas, "p.u.", "Filtered frequency"},
              {RepceMonitorableVariables::ppfr, "p.u.", "Primary frequency response, component base"},
              {RepceMonitorableVariables::psfr, "p.u.", "Secondary frequency response, component base"},
              {RepceMonitorableVariables::qo1, "p.u.", "Reactive-power command of device 1, system base"},
              {RepceMonitorableVariables::qo2, "p.u.", "Reactive-power command of device 2, system base"},
              {RepceMonitorableVariables::qo3, "p.u.", "Reactive-power command of device 3, system base"},
              {RepceMonitorableVariables::qo4, "p.u.", "Reactive-power command of device 4, system base"},
              {RepceMonitorableVariables::qo5, "p.u.", "Reactive-power command of device 5, system base"},
              {RepceMonitorableVariables::qo6, "p.u.", "Reactive-power command of device 6, system base"},
              {RepceMonitorableVariables::po1, "p.u.", "Active-power command of device 1, system base"},
              {RepceMonitorableVariables::po2, "p.u.", "Active-power command of device 2, system base"},
              {RepceMonitorableVariables::po3, "p.u.", "Active-power command of device 3, system base"},
              {RepceMonitorableVariables::po4, "p.u.", "Active-power command of device 4, system base"},
              {RepceMonitorableVariables::po5, "p.u.", "Active-power command of device 5, system base"},
              {RepceMonitorableVariables::po6, "p.u.", "Active-power command of device 6, system base"},
          }},
          .initial_values = {{
              {RepceInitialValues::qo1, "p.u.", "Reactive-power command of device 1"},
              {RepceInitialValues::qo2, "p.u.", "Reactive-power command of device 2"},
              {RepceInitialValues::qo3, "p.u.", "Reactive-power command of device 3"},
              {RepceInitialValues::qo4, "p.u.", "Reactive-power command of device 4"},
              {RepceInitialValues::qo5, "p.u.", "Reactive-power command of device 5"},
              {RepceInitialValues::qo6, "p.u.", "Reactive-power command of device 6"},
              {RepceInitialValues::po1, "p.u.", "Active-power command of device 1"},
              {RepceInitialValues::po2, "p.u.", "Active-power command of device 2"},
              {RepceInitialValues::po3, "p.u.", "Active-power command of device 3"},
              {RepceInitialValues::po4, "p.u.", "Active-power command of device 4"},
              {RepceInitialValues::po5, "p.u.", "Active-power command of device 5"},
              {RepceInitialValues::po6, "p.u.", "Active-power command of device 6"},
              {RepceInitialValues::ir, "p.u.", "Branch current, real component"},
              {RepceInitialValues::ii, "p.u.", "Branch current, imaginary component"},
              {RepceInitialValues::p, "p.u.", "Branch active power"},
              {RepceInitialValues::q, "p.u.", "Branch reactive power"},
              {RepceInitialValues::freq, "p.u.", "Bus frequency"},
              {RepceInitialValues::vaux, "p.u.", "Auxiliary voltage signal"},
              {RepceInitialValues::qaux, "p.u.", "Auxiliary reactive-power signal"},
              {RepceInitialValues::paux, "p.u.", "Auxiliary active-power signal"},
              {RepceInitialValues::vref, "p.u.", "Voltage reference"},
              {RepceInitialValues::qref, "p.u.", "Reactive-power reference"},
              {RepceInitialValues::qpratio, "-", "Ratio of reactive to active power"},
              {RepceInitialValues::pref, "p.u.", "Plant active-power reference"},
              {RepceInitialValues::freqref, "p.u.", "Frequency reference"},
              {RepceInitialValues::qref1, "p.u.", "Reactive-command reference of device 1"},
              {RepceInitialValues::qref2, "p.u.", "Reactive-command reference of device 2"},
              {RepceInitialValues::qref3, "p.u.", "Reactive-command reference of device 3"},
              {RepceInitialValues::qref4, "p.u.", "Reactive-command reference of device 4"},
              {RepceInitialValues::qref5, "p.u.", "Reactive-command reference of device 5"},
              {RepceInitialValues::qref6, "p.u.", "Reactive-command reference of device 6"},
              {RepceInitialValues::pref1, "p.u.", "Active-command reference of device 1"},
              {RepceInitialValues::pref2, "p.u.", "Active-command reference of device 2"},
              {RepceInitialValues::pref3, "p.u.", "Active-command reference of device 3"},
              {RepceInitialValues::pref4, "p.u.", "Active-command reference of device 4"},
              {RepceInitialValues::pref5, "p.u.", "Active-command reference of device 5"},
              {RepceInitialValues::pref6, "p.u.", "Active-command reference of device 6"},
          }},
      };

      static_assert(REPCE_MANIFEST.complete());
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
