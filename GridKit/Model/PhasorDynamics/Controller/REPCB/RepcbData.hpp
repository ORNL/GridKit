/**
 * @file RepcbData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the REPCB plant control model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Parameter keys for the REPCB plant control model.
      enum class RepcbParameters : size_t
      {
        MVABase,   ///< \f$S^\mathrm{base}\f$ Component power base
        RefFlag,   ///< \f$M_\mathrm{ref}\f$ Reactive-loop reference selector
        VcompFlag, ///< \f$s_\mathrm{comp}\f$ Voltage compensation selector
        Freqflag,  ///< \f$s_\mathrm{freq}\f$ Active-power loop flag
        Tfltr,     ///< \f$T_\mathrm{fltr}\f$ Voltage and reactive-power filter time constant
        Kp,        ///< \f$K_\mathrm{p}\f$ Reactive-loop proportional gain
        Ki,        ///< \f$K_\mathrm{i}\f$ Reactive-loop integral gain
        Tft,       ///< \f$T_\mathrm{ft}\f$ Reactive-command lead time constant
        Tfv,       ///< \f$T_\mathrm{fv}\f$ Reactive-command lag time constant
        Vfrz,      ///< \f$V^\mathrm{frz}\f$ Voltage below which the reactive-loop integrator is frozen
        Rc,        ///< \f$R_c\f$ Line-drop compensation resistance
        Xc,        ///< \f$X_c\f$ Line-drop compensation reactance
        Kc,        ///< \f$K_c\f$ Reactive droop gain
        emax,      ///< \f$e^{\max}\f$ Maximum reactive-loop error
        emin,      ///< \f$e^{\min}\f$ Minimum reactive-loop error
        dbd,       ///< \f$D_\mathrm{bd}\f$ Reactive-loop deadband
        Qmax,      ///< \f$Q^{\max}\f$ Maximum reactive-loop output
        Qmin,      ///< \f$Q^{\min}\f$ Minimum reactive-loop output
        Kpg,       ///< \f$K_\mathrm{pg}\f$ Active-loop proportional gain
        Kig,       ///< \f$K_\mathrm{ig}\f$ Active-loop integral gain
        Tp,        ///< \f$T_\mathrm{p}\f$ Active-power filter time constant
        fdbd1,     ///< \f$D_\mathrm{bd1}^f\f$ Lower frequency deadband threshold
        fdbd2,     ///< \f$D_\mathrm{bd2}^f\f$ Upper frequency deadband threshold
        femax,     ///< \f$e_P^{\max}\f$ Maximum active-loop error
        femin,     ///< \f$e_P^{\min}\f$ Minimum active-loop error
        Pmax,      ///< \f$P^{\max}\f$ Maximum active-power command
        Pmin,      ///< \f$P^{\min}\f$ Minimum active-power command
        Tlag,      ///< \f$T_\mathrm{lag}\f$ Active-power command lag time constant
        Ddn,       ///< \f$D_\mathrm{dn}\f$ Droop gain above the reference frequency
        Dup,       ///< \f$D_\mathrm{up}\f$ Droop gain below the reference frequency
        Kw1,       ///< \f$K_{\mathrm{w},1}\f$ Reactive-command weight of device 1
        Kz1,       ///< \f$K_{\mathrm{z},1}\f$ Active-command weight of device 1
        Tw1,       ///< \f$T_{\mathrm{w},1}\f$ Command lag time constant of device 1
        Kw2,       ///< \f$K_{\mathrm{w},2}\f$ Reactive-command weight of device 2
        Kz2,       ///< \f$K_{\mathrm{z},2}\f$ Active-command weight of device 2
        Tw2,       ///< \f$T_{\mathrm{w},2}\f$ Command lag time constant of device 2
        Kw3,       ///< \f$K_{\mathrm{w},3}\f$ Reactive-command weight of device 3
        Kz3,       ///< \f$K_{\mathrm{z},3}\f$ Active-command weight of device 3
        Tw3,       ///< \f$T_{\mathrm{w},3}\f$ Command lag time constant of device 3
        Kw4,       ///< \f$K_{\mathrm{w},4}\f$ Reactive-command weight of device 4
        Kz4,       ///< \f$K_{\mathrm{z},4}\f$ Active-command weight of device 4
        Tw4,       ///< \f$T_{\mathrm{w},4}\f$ Command lag time constant of device 4
        Kw5,       ///< \f$K_{\mathrm{w},5}\f$ Reactive-command weight of device 5
        Kz5,       ///< \f$K_{\mathrm{z},5}\f$ Active-command weight of device 5
        Tw5,       ///< \f$T_{\mathrm{w},5}\f$ Command lag time constant of device 5
        Kw6,       ///< \f$K_{\mathrm{w},6}\f$ Reactive-command weight of device 6
        Kz6,       ///< \f$K_{\mathrm{z},6}\f$ Active-command weight of device 6
        Tw6,       ///< \f$T_{\mathrm{w},6}\f$ Command lag time constant of device 6
        Kw7,       ///< \f$K_{\mathrm{w},7}\f$ Reactive-command weight of device 7
        Kz7,       ///< \f$K_{\mathrm{z},7}\f$ Active-command weight of device 7
        Tw7,       ///< \f$T_{\mathrm{w},7}\f$ Command lag time constant of device 7
        Kw8,       ///< \f$K_{\mathrm{w},8}\f$ Reactive-command weight of device 8
        Kz8,       ///< \f$K_{\mathrm{z},8}\f$ Active-command weight of device 8
        Tw8,       ///< \f$T_{\mathrm{w},8}\f$ Command lag time constant of device 8
        Kw9,       ///< \f$K_{\mathrm{w},9}\f$ Reactive-command weight of device 9
        Kz9,       ///< \f$K_{\mathrm{z},9}\f$ Active-command weight of device 9
        Tw9,       ///< \f$T_{\mathrm{w},9}\f$ Command lag time constant of device 9
        Kw10,      ///< \f$K_{\mathrm{w},10}\f$ Reactive-command weight of device 10
        Kz10,      ///< \f$K_{\mathrm{z},10}\f$ Active-command weight of device 10
        Tw10,      ///< \f$T_{\mathrm{w},10}\f$ Command lag time constant of device 10
      };

      /// Buses for the REPCB plant control model.
      enum class RepcbBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the REPCB plant control model.
      enum class RepcbSignalInputs : size_t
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
        pfaref,  ///< Optional power-factor angle reference signal ID
        pref,    ///< Optional plant active-power reference signal ID
        freqref, ///< Optional frequency reference signal ID
        wref1,   ///< Optional reactive-command offset of device 1 signal ID
        wref2,   ///< Optional reactive-command offset of device 2 signal ID
        wref3,   ///< Optional reactive-command offset of device 3 signal ID
        wref4,   ///< Optional reactive-command offset of device 4 signal ID
        wref5,   ///< Optional reactive-command offset of device 5 signal ID
        wref6,   ///< Optional reactive-command offset of device 6 signal ID
        wref7,   ///< Optional reactive-command offset of device 7 signal ID
        wref8,   ///< Optional reactive-command offset of device 8 signal ID
        wref9,   ///< Optional reactive-command offset of device 9 signal ID
        wref10,  ///< Optional reactive-command offset of device 10 signal ID
        pref1,   ///< Optional active-command offset of device 1 signal ID
        pref2,   ///< Optional active-command offset of device 2 signal ID
        pref3,   ///< Optional active-command offset of device 3 signal ID
        pref4,   ///< Optional active-command offset of device 4 signal ID
        pref5,   ///< Optional active-command offset of device 5 signal ID
        pref6,   ///< Optional active-command offset of device 6 signal ID
        pref7,   ///< Optional active-command offset of device 7 signal ID
        pref8,   ///< Optional active-command offset of device 8 signal ID
        pref9,   ///< Optional active-command offset of device 9 signal ID
        pref10,  ///< Optional active-command offset of device 10 signal ID
      };

      /// Signal outputs for the REPCB plant control model.
      enum class RepcbSignalOutputs : size_t
      {
        wo1,  ///< Optional reactive-power command of device 1 signal ID
        wo2,  ///< Optional reactive-power command of device 2 signal ID
        wo3,  ///< Optional reactive-power command of device 3 signal ID
        wo4,  ///< Optional reactive-power command of device 4 signal ID
        wo5,  ///< Optional reactive-power command of device 5 signal ID
        wo6,  ///< Optional reactive-power command of device 6 signal ID
        wo7,  ///< Optional reactive-power command of device 7 signal ID
        wo8,  ///< Optional reactive-power command of device 8 signal ID
        wo9,  ///< Optional reactive-power command of device 9 signal ID
        wo10, ///< Optional reactive-power command of device 10 signal ID
        po1,  ///< Optional active-power command of device 1 signal ID
        po2,  ///< Optional active-power command of device 2 signal ID
        po3,  ///< Optional active-power command of device 3 signal ID
        po4,  ///< Optional active-power command of device 4 signal ID
        po5,  ///< Optional active-power command of device 5 signal ID
        po6,  ///< Optional active-power command of device 6 signal ID
        po7,  ///< Optional active-power command of device 7 signal ID
        po8,  ///< Optional active-power command of device 8 signal ID
        po9,  ///< Optional active-power command of device 9 signal ID
        po10, ///< Optional active-power command of device 10 signal ID
      };

      /// Variables available through the monitor interface.
      enum class RepcbMonitorableVariables : size_t
      {
        wext,  ///< Plant reactive-power command (system base)
        pext,  ///< Plant active-power command (system base)
        vmeas, ///< Filtered control voltage
        qmeas, ///< Filtered reactive power (component base)
        pmeas, ///< Filtered active power (component base)
        wo1,   ///< Reactive-power command of device 1 (system base)
        wo2,   ///< Reactive-power command of device 2 (system base)
        wo3,   ///< Reactive-power command of device 3 (system base)
        wo4,   ///< Reactive-power command of device 4 (system base)
        wo5,   ///< Reactive-power command of device 5 (system base)
        wo6,   ///< Reactive-power command of device 6 (system base)
        wo7,   ///< Reactive-power command of device 7 (system base)
        wo8,   ///< Reactive-power command of device 8 (system base)
        wo9,   ///< Reactive-power command of device 9 (system base)
        wo10,  ///< Reactive-power command of device 10 (system base)
        po1,   ///< Active-power command of device 1 (system base)
        po2,   ///< Active-power command of device 2 (system base)
        po3,   ///< Active-power command of device 3 (system base)
        po4,   ///< Active-power command of device 4 (system base)
        po5,   ///< Active-power command of device 5 (system base)
        po6,   ///< Active-power command of device 6 (system base)
        po7,   ///< Active-power command of device 7 (system base)
        po8,   ///< Active-power command of device 8 (system base)
        po9,   ///< Active-power command of device 9 (system base)
        po10,  ///< Active-power command of device 10 (system base)
      };

      /// Initial values for the REPCB plant control model.
      enum class RepcbInitialValues : size_t
      {
        wo1,     ///< Reactive-power command of device 1
        wo2,     ///< Reactive-power command of device 2
        wo3,     ///< Reactive-power command of device 3
        wo4,     ///< Reactive-power command of device 4
        wo5,     ///< Reactive-power command of device 5
        wo6,     ///< Reactive-power command of device 6
        wo7,     ///< Reactive-power command of device 7
        wo8,     ///< Reactive-power command of device 8
        wo9,     ///< Reactive-power command of device 9
        wo10,    ///< Reactive-power command of device 10
        po1,     ///< Active-power command of device 1
        po2,     ///< Active-power command of device 2
        po3,     ///< Active-power command of device 3
        po4,     ///< Active-power command of device 4
        po5,     ///< Active-power command of device 5
        po6,     ///< Active-power command of device 6
        po7,     ///< Active-power command of device 7
        po8,     ///< Active-power command of device 8
        po9,     ///< Active-power command of device 9
        po10,    ///< Active-power command of device 10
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
        pfaref,  ///< Power-factor angle reference
        pref,    ///< Plant active-power reference
        freqref, ///< Frequency reference
        wref1,   ///< Reactive-command offset of device 1
        wref2,   ///< Reactive-command offset of device 2
        wref3,   ///< Reactive-command offset of device 3
        wref4,   ///< Reactive-command offset of device 4
        wref5,   ///< Reactive-command offset of device 5
        wref6,   ///< Reactive-command offset of device 6
        wref7,   ///< Reactive-command offset of device 7
        wref8,   ///< Reactive-command offset of device 8
        wref9,   ///< Reactive-command offset of device 9
        wref10,  ///< Reactive-command offset of device 10
        pref1,   ///< Active-command offset of device 1
        pref2,   ///< Active-command offset of device 2
        pref3,   ///< Active-command offset of device 3
        pref4,   ///< Active-command offset of device 4
        pref5,   ///< Active-command offset of device 5
        pref6,   ///< Active-command offset of device 6
        pref7,   ///< Active-command offset of device 7
        pref8,   ///< Active-command offset of device 8
        pref9,   ///< Active-command offset of device 9
        pref10,  ///< Active-command offset of device 10
      };

      /**
       * @brief Model data for REPCB: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Repcb
       */
      template <typename real_type, typename index_type>
      using RepcbData =
          ComponentData<real_type,
                        index_type,
                        RepcbParameters,
                        RepcbBuses,
                        RepcbSignalInputs,
                        RepcbSignalOutputs,
                        RepcbMonitorableVariables,
                        RepcbInitialValues>;

      /// Type of the manifest of the REPCB data
      using RepcbManifest = ComponentManifest<RepcbParameters,
                                              RepcbBuses,
                                              RepcbSignalInputs,
                                              RepcbSignalOutputs,
                                              RepcbMonitorableVariables,
                                              RepcbInitialValues>;

      /// Units, symbols and descriptions of the REPCB data
      inline constexpr RepcbManifest REPCB_MANIFEST{
          .class_name     = "Repcb",
          .description    = "Renewable energy plant control model for several devices",
          .parameters     = {{
              {RepcbParameters::MVABase, "MVA", "S^\\mathrm{base}", "Component power base"},
              {RepcbParameters::RefFlag, "integer", "M_\\mathrm{ref}", "Reactive-loop reference selector"},
              {RepcbParameters::VcompFlag, "boolean", "s_\\mathrm{comp}", "Voltage compensation selector"},
              {RepcbParameters::Freqflag, "boolean", "s_\\mathrm{freq}", "Active-power loop flag"},
              {RepcbParameters::Tfltr, "s", "T_\\mathrm{fltr}", "Voltage and reactive-power filter time constant"},
              {RepcbParameters::Kp, "p.u.", "K_\\mathrm{p}", "Reactive-loop proportional gain"},
              {RepcbParameters::Ki, "p.u./s", "K_\\mathrm{i}", "Reactive-loop integral gain"},
              {RepcbParameters::Tft, "s", "T_\\mathrm{ft}", "Reactive-command lead time constant"},
              {RepcbParameters::Tfv, "s", "T_\\mathrm{fv}", "Reactive-command lag time constant"},
              {RepcbParameters::Vfrz, "p.u.", "V^\\mathrm{frz}", "Voltage below which the reactive-loop integrator is frozen"},
              {RepcbParameters::Rc, "p.u.", "R_c", "Line-drop compensation resistance"},
              {RepcbParameters::Xc, "p.u.", "X_c", "Line-drop compensation reactance"},
              {RepcbParameters::Kc, "p.u.", "K_c", "Reactive droop gain"},
              {RepcbParameters::emax, "p.u.", "e^{\\max}", "Maximum reactive-loop error"},
              {RepcbParameters::emin, "p.u.", "e^{\\min}", "Minimum reactive-loop error"},
              {RepcbParameters::dbd, "p.u.", "D_\\mathrm{bd}", "Reactive-loop deadband"},
              {RepcbParameters::Qmax, "p.u.", "Q^{\\max}", "Maximum reactive-loop output"},
              {RepcbParameters::Qmin, "p.u.", "Q^{\\min}", "Minimum reactive-loop output"},
              {RepcbParameters::Kpg, "p.u.", "K_\\mathrm{pg}", "Active-loop proportional gain"},
              {RepcbParameters::Kig, "p.u./s", "K_\\mathrm{ig}", "Active-loop integral gain"},
              {RepcbParameters::Tp, "s", "T_\\mathrm{p}", "Active-power filter time constant"},
              {RepcbParameters::fdbd1, "p.u.", "D_\\mathrm{bd1}^f", "Lower frequency deadband threshold"},
              {RepcbParameters::fdbd2, "p.u.", "D_\\mathrm{bd2}^f", "Upper frequency deadband threshold"},
              {RepcbParameters::femax, "p.u.", "e_P^{\\max}", "Maximum active-loop error"},
              {RepcbParameters::femin, "p.u.", "e_P^{\\min}", "Minimum active-loop error"},
              {RepcbParameters::Pmax, "p.u.", "P^{\\max}", "Maximum active-power command"},
              {RepcbParameters::Pmin, "p.u.", "P^{\\min}", "Minimum active-power command"},
              {RepcbParameters::Tlag, "s", "T_\\mathrm{lag}", "Active-power command lag time constant"},
              {RepcbParameters::Ddn, "p.u.", "D_\\mathrm{dn}", "Droop gain above the reference frequency"},
              {RepcbParameters::Dup, "p.u.", "D_\\mathrm{up}", "Droop gain below the reference frequency"},
              {RepcbParameters::Kw1, "p.u.", "K_{\\mathrm{w},1}", "Reactive-command weight of device 1"},
              {RepcbParameters::Kz1, "p.u.", "K_{\\mathrm{z},1}", "Active-command weight of device 1"},
              {RepcbParameters::Tw1, "s", "T_{\\mathrm{w},1}", "Command lag time constant of device 1"},
              {RepcbParameters::Kw2, "p.u.", "K_{\\mathrm{w},2}", "Reactive-command weight of device 2"},
              {RepcbParameters::Kz2, "p.u.", "K_{\\mathrm{z},2}", "Active-command weight of device 2"},
              {RepcbParameters::Tw2, "s", "T_{\\mathrm{w},2}", "Command lag time constant of device 2"},
              {RepcbParameters::Kw3, "p.u.", "K_{\\mathrm{w},3}", "Reactive-command weight of device 3"},
              {RepcbParameters::Kz3, "p.u.", "K_{\\mathrm{z},3}", "Active-command weight of device 3"},
              {RepcbParameters::Tw3, "s", "T_{\\mathrm{w},3}", "Command lag time constant of device 3"},
              {RepcbParameters::Kw4, "p.u.", "K_{\\mathrm{w},4}", "Reactive-command weight of device 4"},
              {RepcbParameters::Kz4, "p.u.", "K_{\\mathrm{z},4}", "Active-command weight of device 4"},
              {RepcbParameters::Tw4, "s", "T_{\\mathrm{w},4}", "Command lag time constant of device 4"},
              {RepcbParameters::Kw5, "p.u.", "K_{\\mathrm{w},5}", "Reactive-command weight of device 5"},
              {RepcbParameters::Kz5, "p.u.", "K_{\\mathrm{z},5}", "Active-command weight of device 5"},
              {RepcbParameters::Tw5, "s", "T_{\\mathrm{w},5}", "Command lag time constant of device 5"},
              {RepcbParameters::Kw6, "p.u.", "K_{\\mathrm{w},6}", "Reactive-command weight of device 6"},
              {RepcbParameters::Kz6, "p.u.", "K_{\\mathrm{z},6}", "Active-command weight of device 6"},
              {RepcbParameters::Tw6, "s", "T_{\\mathrm{w},6}", "Command lag time constant of device 6"},
              {RepcbParameters::Kw7, "p.u.", "K_{\\mathrm{w},7}", "Reactive-command weight of device 7"},
              {RepcbParameters::Kz7, "p.u.", "K_{\\mathrm{z},7}", "Active-command weight of device 7"},
              {RepcbParameters::Tw7, "s", "T_{\\mathrm{w},7}", "Command lag time constant of device 7"},
              {RepcbParameters::Kw8, "p.u.", "K_{\\mathrm{w},8}", "Reactive-command weight of device 8"},
              {RepcbParameters::Kz8, "p.u.", "K_{\\mathrm{z},8}", "Active-command weight of device 8"},
              {RepcbParameters::Tw8, "s", "T_{\\mathrm{w},8}", "Command lag time constant of device 8"},
              {RepcbParameters::Kw9, "p.u.", "K_{\\mathrm{w},9}", "Reactive-command weight of device 9"},
              {RepcbParameters::Kz9, "p.u.", "K_{\\mathrm{z},9}", "Active-command weight of device 9"},
              {RepcbParameters::Tw9, "s", "T_{\\mathrm{w},9}", "Command lag time constant of device 9"},
              {RepcbParameters::Kw10, "p.u.", "K_{\\mathrm{w},10}", "Reactive-command weight of device 10"},
              {RepcbParameters::Kz10, "p.u.", "K_{\\mathrm{z},10}", "Active-command weight of device 10"},
              {RepcbParameters::Tw10, "s", "T_{\\mathrm{w},10}", "Command lag time constant of device 10"},
          }},
          .buses          = {{
              {RepcbBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {RepcbSignalInputs::ir, "Branch current, real component, system base"},
              {RepcbSignalInputs::ii, "Branch current, imaginary component, system base"},
              {RepcbSignalInputs::p, "Branch active power, system base"},
              {RepcbSignalInputs::q, "Branch reactive power, system base"},
              {RepcbSignalInputs::freq, "Bus frequency"},
              {RepcbSignalInputs::vaux, "Auxiliary voltage signal"},
              {RepcbSignalInputs::qaux, "Auxiliary reactive-power signal, system base"},
              {RepcbSignalInputs::paux, "Auxiliary active-power signal, system base"},
              {RepcbSignalInputs::vref, "Voltage reference"},
              {RepcbSignalInputs::qref, "Reactive-power reference, system base"},
              {RepcbSignalInputs::pfaref, "Power-factor angle reference"},
              {RepcbSignalInputs::pref, "Plant active-power reference, system base"},
              {RepcbSignalInputs::freqref, "Frequency reference"},
              {RepcbSignalInputs::wref1, "Reactive-command offset of device 1"},
              {RepcbSignalInputs::wref2, "Reactive-command offset of device 2"},
              {RepcbSignalInputs::wref3, "Reactive-command offset of device 3"},
              {RepcbSignalInputs::wref4, "Reactive-command offset of device 4"},
              {RepcbSignalInputs::wref5, "Reactive-command offset of device 5"},
              {RepcbSignalInputs::wref6, "Reactive-command offset of device 6"},
              {RepcbSignalInputs::wref7, "Reactive-command offset of device 7"},
              {RepcbSignalInputs::wref8, "Reactive-command offset of device 8"},
              {RepcbSignalInputs::wref9, "Reactive-command offset of device 9"},
              {RepcbSignalInputs::wref10, "Reactive-command offset of device 10"},
              {RepcbSignalInputs::pref1, "Active-command offset of device 1"},
              {RepcbSignalInputs::pref2, "Active-command offset of device 2"},
              {RepcbSignalInputs::pref3, "Active-command offset of device 3"},
              {RepcbSignalInputs::pref4, "Active-command offset of device 4"},
              {RepcbSignalInputs::pref5, "Active-command offset of device 5"},
              {RepcbSignalInputs::pref6, "Active-command offset of device 6"},
              {RepcbSignalInputs::pref7, "Active-command offset of device 7"},
              {RepcbSignalInputs::pref8, "Active-command offset of device 8"},
              {RepcbSignalInputs::pref9, "Active-command offset of device 9"},
              {RepcbSignalInputs::pref10, "Active-command offset of device 10"},
          }},
          .outputs        = {{
              {RepcbSignalOutputs::wo1, "Reactive-power command of device 1"},
              {RepcbSignalOutputs::wo2, "Reactive-power command of device 2"},
              {RepcbSignalOutputs::wo3, "Reactive-power command of device 3"},
              {RepcbSignalOutputs::wo4, "Reactive-power command of device 4"},
              {RepcbSignalOutputs::wo5, "Reactive-power command of device 5"},
              {RepcbSignalOutputs::wo6, "Reactive-power command of device 6"},
              {RepcbSignalOutputs::wo7, "Reactive-power command of device 7"},
              {RepcbSignalOutputs::wo8, "Reactive-power command of device 8"},
              {RepcbSignalOutputs::wo9, "Reactive-power command of device 9"},
              {RepcbSignalOutputs::wo10, "Reactive-power command of device 10"},
              {RepcbSignalOutputs::po1, "Active-power command of device 1"},
              {RepcbSignalOutputs::po2, "Active-power command of device 2"},
              {RepcbSignalOutputs::po3, "Active-power command of device 3"},
              {RepcbSignalOutputs::po4, "Active-power command of device 4"},
              {RepcbSignalOutputs::po5, "Active-power command of device 5"},
              {RepcbSignalOutputs::po6, "Active-power command of device 6"},
              {RepcbSignalOutputs::po7, "Active-power command of device 7"},
              {RepcbSignalOutputs::po8, "Active-power command of device 8"},
              {RepcbSignalOutputs::po9, "Active-power command of device 9"},
              {RepcbSignalOutputs::po10, "Active-power command of device 10"},
          }},
          .monitors       = {{
              {RepcbMonitorableVariables::wext, "p.u.", "Plant reactive-power command, system base"},
              {RepcbMonitorableVariables::pext, "p.u.", "Plant active-power command, system base"},
              {RepcbMonitorableVariables::vmeas, "p.u.", "Filtered control voltage"},
              {RepcbMonitorableVariables::qmeas, "p.u.", "Filtered reactive power, component base"},
              {RepcbMonitorableVariables::pmeas, "p.u.", "Filtered active power, component base"},
              {RepcbMonitorableVariables::wo1, "p.u.", "Reactive-power command of device 1, system base"},
              {RepcbMonitorableVariables::wo2, "p.u.", "Reactive-power command of device 2, system base"},
              {RepcbMonitorableVariables::wo3, "p.u.", "Reactive-power command of device 3, system base"},
              {RepcbMonitorableVariables::wo4, "p.u.", "Reactive-power command of device 4, system base"},
              {RepcbMonitorableVariables::wo5, "p.u.", "Reactive-power command of device 5, system base"},
              {RepcbMonitorableVariables::wo6, "p.u.", "Reactive-power command of device 6, system base"},
              {RepcbMonitorableVariables::wo7, "p.u.", "Reactive-power command of device 7, system base"},
              {RepcbMonitorableVariables::wo8, "p.u.", "Reactive-power command of device 8, system base"},
              {RepcbMonitorableVariables::wo9, "p.u.", "Reactive-power command of device 9, system base"},
              {RepcbMonitorableVariables::wo10, "p.u.", "Reactive-power command of device 10, system base"},
              {RepcbMonitorableVariables::po1, "p.u.", "Active-power command of device 1, system base"},
              {RepcbMonitorableVariables::po2, "p.u.", "Active-power command of device 2, system base"},
              {RepcbMonitorableVariables::po3, "p.u.", "Active-power command of device 3, system base"},
              {RepcbMonitorableVariables::po4, "p.u.", "Active-power command of device 4, system base"},
              {RepcbMonitorableVariables::po5, "p.u.", "Active-power command of device 5, system base"},
              {RepcbMonitorableVariables::po6, "p.u.", "Active-power command of device 6, system base"},
              {RepcbMonitorableVariables::po7, "p.u.", "Active-power command of device 7, system base"},
              {RepcbMonitorableVariables::po8, "p.u.", "Active-power command of device 8, system base"},
              {RepcbMonitorableVariables::po9, "p.u.", "Active-power command of device 9, system base"},
              {RepcbMonitorableVariables::po10, "p.u.", "Active-power command of device 10, system base"},
          }},
          .initial_values = {{
              {RepcbInitialValues::wo1, "p.u.", "Reactive-power command of device 1"},
              {RepcbInitialValues::wo2, "p.u.", "Reactive-power command of device 2"},
              {RepcbInitialValues::wo3, "p.u.", "Reactive-power command of device 3"},
              {RepcbInitialValues::wo4, "p.u.", "Reactive-power command of device 4"},
              {RepcbInitialValues::wo5, "p.u.", "Reactive-power command of device 5"},
              {RepcbInitialValues::wo6, "p.u.", "Reactive-power command of device 6"},
              {RepcbInitialValues::wo7, "p.u.", "Reactive-power command of device 7"},
              {RepcbInitialValues::wo8, "p.u.", "Reactive-power command of device 8"},
              {RepcbInitialValues::wo9, "p.u.", "Reactive-power command of device 9"},
              {RepcbInitialValues::wo10, "p.u.", "Reactive-power command of device 10"},
              {RepcbInitialValues::po1, "p.u.", "Active-power command of device 1"},
              {RepcbInitialValues::po2, "p.u.", "Active-power command of device 2"},
              {RepcbInitialValues::po3, "p.u.", "Active-power command of device 3"},
              {RepcbInitialValues::po4, "p.u.", "Active-power command of device 4"},
              {RepcbInitialValues::po5, "p.u.", "Active-power command of device 5"},
              {RepcbInitialValues::po6, "p.u.", "Active-power command of device 6"},
              {RepcbInitialValues::po7, "p.u.", "Active-power command of device 7"},
              {RepcbInitialValues::po8, "p.u.", "Active-power command of device 8"},
              {RepcbInitialValues::po9, "p.u.", "Active-power command of device 9"},
              {RepcbInitialValues::po10, "p.u.", "Active-power command of device 10"},
              {RepcbInitialValues::ir, "p.u.", "Branch current, real component"},
              {RepcbInitialValues::ii, "p.u.", "Branch current, imaginary component"},
              {RepcbInitialValues::p, "p.u.", "Branch active power"},
              {RepcbInitialValues::q, "p.u.", "Branch reactive power"},
              {RepcbInitialValues::freq, "p.u.", "Bus frequency"},
              {RepcbInitialValues::vaux, "p.u.", "Auxiliary voltage signal"},
              {RepcbInitialValues::qaux, "p.u.", "Auxiliary reactive-power signal"},
              {RepcbInitialValues::paux, "p.u.", "Auxiliary active-power signal"},
              {RepcbInitialValues::vref, "p.u.", "Voltage reference"},
              {RepcbInitialValues::qref, "p.u.", "Reactive-power reference"},
              {RepcbInitialValues::pfaref, "rad", "Power-factor angle reference"},
              {RepcbInitialValues::pref, "p.u.", "Plant active-power reference"},
              {RepcbInitialValues::freqref, "p.u.", "Frequency reference"},
              {RepcbInitialValues::wref1, "p.u.", "Reactive-command offset of device 1"},
              {RepcbInitialValues::wref2, "p.u.", "Reactive-command offset of device 2"},
              {RepcbInitialValues::wref3, "p.u.", "Reactive-command offset of device 3"},
              {RepcbInitialValues::wref4, "p.u.", "Reactive-command offset of device 4"},
              {RepcbInitialValues::wref5, "p.u.", "Reactive-command offset of device 5"},
              {RepcbInitialValues::wref6, "p.u.", "Reactive-command offset of device 6"},
              {RepcbInitialValues::wref7, "p.u.", "Reactive-command offset of device 7"},
              {RepcbInitialValues::wref8, "p.u.", "Reactive-command offset of device 8"},
              {RepcbInitialValues::wref9, "p.u.", "Reactive-command offset of device 9"},
              {RepcbInitialValues::wref10, "p.u.", "Reactive-command offset of device 10"},
              {RepcbInitialValues::pref1, "p.u.", "Active-command offset of device 1"},
              {RepcbInitialValues::pref2, "p.u.", "Active-command offset of device 2"},
              {RepcbInitialValues::pref3, "p.u.", "Active-command offset of device 3"},
              {RepcbInitialValues::pref4, "p.u.", "Active-command offset of device 4"},
              {RepcbInitialValues::pref5, "p.u.", "Active-command offset of device 5"},
              {RepcbInitialValues::pref6, "p.u.", "Active-command offset of device 6"},
              {RepcbInitialValues::pref7, "p.u.", "Active-command offset of device 7"},
              {RepcbInitialValues::pref8, "p.u.", "Active-command offset of device 8"},
              {RepcbInitialValues::pref9, "p.u.", "Active-command offset of device 9"},
              {RepcbInitialValues::pref10, "p.u.", "Active-command offset of device 10"},
          }},
      };

      static_assert(REPCB_MANIFEST.complete());
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
