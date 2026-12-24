/**
 * @file RepccData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the REPCC plant control model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Parameter keys for the REPCC plant control model.
      enum class RepccParameters : size_t
      {
        Pefd_Flag,  ///< \f$s_\mathrm{PE}\f$ Active-power feedback flag
        Ffwrd_Flag, ///< \f$s_\mathrm{FF}\f$ Active-power feedforward flag
        RefFlag,    ///< \f$M_\mathrm{ref}\f$ Reactive-loop reference selector
        VcompFlag,  ///< \f$s_\mathrm{comp}\f$ Voltage compensation selector
        Freqflag,   ///< \f$s_\mathrm{freq}\f$ Active-power loop flag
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
        dbd,        ///< \f$D_\mathrm{bd}\f$ Reactive-loop deadband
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
        MVABase,    ///< \f$S^\mathrm{base}\f$ Component power base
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
        dfmax,      ///< \f$\Delta f^{\max}\f$ Maximum frequency error
        dfmin,      ///< \f$\Delta f^{\min}\f$ Minimum frequency error
        MSSFlag,    ///< \f$M_\mathrm{MSS}\f$ Shunt switching flag
        QVFlag,     ///< \f$s_\mathrm{QV}\f$ Reactive loop flag
        Vfreq,      ///< \f$V^\mathrm{freq}\f$ Voltage below which the frequency error is zero
        frmax,      ///< \f$R_f^{\max}\f$ Maximum rate of the measured frequency
        frmin,      ///< \f$R_f^{\min}\f$ Minimum rate of the measured frequency
      };

      /// Buses for the REPCC plant control model.
      enum class RepccBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the REPCC plant control model.
      enum class RepccSignalInputs : size_t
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
      };

      /// Signal outputs for the REPCC plant control model.
      enum class RepccSignalOutputs : size_t
      {
        qext, ///< Optional reactive-power command signal ID
        pext, ///< Optional active-power command signal ID
      };

      /// Variables available through the monitor interface.
      enum class RepccMonitorableVariables : size_t
      {
        qext,  ///< Reactive-power command (system base)
        pext,  ///< Active-power command (system base)
        vmeas, ///< Filtered compensated voltage
        vreg,  ///< Filtered regulated-bus voltage
        qmeas, ///< Filtered reactive power (component base)
        pmeas, ///< Filtered active power (component base)
        fmeas, ///< Filtered frequency
      };

      /// Initial values for the REPCC plant control model.
      enum class RepccInitialValues : size_t
      {
        qext,    ///< Reactive-power command
        pext,    ///< Active-power command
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
      };

      /**
       * @brief Model data for REPCC: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Repcc
       */
      template <typename real_type, typename index_type>
      using RepccData =
          ComponentData<real_type,
                        index_type,
                        RepccParameters,
                        RepccBuses,
                        RepccSignalInputs,
                        RepccSignalOutputs,
                        RepccMonitorableVariables,
                        RepccInitialValues>;

      /// Type of the manifest of the REPCC data
      using RepccManifest = ComponentManifest<RepccParameters,
                                              RepccBuses,
                                              RepccSignalInputs,
                                              RepccSignalOutputs,
                                              RepccMonitorableVariables,
                                              RepccInitialValues>;

      /// Units, symbols and descriptions of the REPCC data
      inline constexpr RepccManifest REPCC_MANIFEST{
          .class_name     = "Repcc",
          .description    = "Renewable energy plant control model with rate limits and power feedforward",
          .parameters     = {{
              {RepccParameters::Pefd_Flag, "boolean", "s_\\mathrm{PE}", "Active-power feedback flag"},
              {RepccParameters::Ffwrd_Flag, "boolean", "s_\\mathrm{FF}", "Active-power feedforward flag"},
              {RepccParameters::RefFlag, "integer", "M_\\mathrm{ref}", "Reactive-loop reference selector"},
              {RepccParameters::VcompFlag, "boolean", "s_\\mathrm{comp}", "Voltage compensation selector"},
              {RepccParameters::Freqflag, "boolean", "s_\\mathrm{freq}", "Active-power loop flag"},
              {RepccParameters::Tfltr, "s", "T_\\mathrm{fltr}", "Voltage and reactive-power filter time constant"},
              {RepccParameters::Kp, "p.u.", "K_\\mathrm{p}", "Reactive-loop proportional gain"},
              {RepccParameters::Ki, "p.u./s", "K_\\mathrm{i}", "Reactive-loop integral gain"},
              {RepccParameters::Tft, "s", "T_\\mathrm{ft}", "Reactive-command lead time constant"},
              {RepccParameters::Tfv, "s", "T_\\mathrm{fv}", "Reactive-command lag time constant"},
              {RepccParameters::Vfrz, "p.u.", "V^\\mathrm{frz}", "Voltage below which the control states are frozen"},
              {RepccParameters::Rc, "p.u.", "R_c", "Line-drop compensation resistance"},
              {RepccParameters::Xc, "p.u.", "X_c", "Line-drop compensation reactance"},
              {RepccParameters::Kc, "p.u.", "K_c", "Reactive droop gain"},
              {RepccParameters::emax, "p.u.", "e^{\\max}", "Maximum reactive-loop error"},
              {RepccParameters::emin, "p.u.", "e^{\\min}", "Minimum reactive-loop error"},
              {RepccParameters::dbd, "p.u.", "D_\\mathrm{bd}", "Reactive-loop deadband"},
              {RepccParameters::Qvmax, "p.u.", "Q_v^{\\max}", "Maximum reactive-loop output"},
              {RepccParameters::Qvmin, "p.u.", "Q_v^{\\min}", "Minimum reactive-loop output"},
              {RepccParameters::Kpg, "p.u.", "K_\\mathrm{pg}", "Active-loop proportional gain"},
              {RepccParameters::Kig, "p.u./s", "K_\\mathrm{ig}", "Active-loop integral gain"},
              {RepccParameters::Tp, "s", "T_\\mathrm{p}", "Active-power filter time constant"},
              {RepccParameters::fdbd1, "p.u.", "D_\\mathrm{bd1}^f", "Lower frequency deadband threshold"},
              {RepccParameters::fdbd2, "p.u.", "D_\\mathrm{bd2}^f", "Upper frequency deadband threshold"},
              {RepccParameters::femax, "p.u.", "e_P^{\\max}", "Maximum active-loop error"},
              {RepccParameters::femin, "p.u.", "e_P^{\\min}", "Minimum active-loop error"},
              {RepccParameters::Pmax, "p.u.", "P^{\\max}", "Maximum active-power command"},
              {RepccParameters::Pmin, "p.u.", "P^{\\min}", "Minimum active-power command"},
              {RepccParameters::Tlag, "s", "T_\\mathrm{lag}", "Active-power command lag time constant"},
              {RepccParameters::Ddn, "p.u.", "D_\\mathrm{dn}", "Droop gain above the reference frequency"},
              {RepccParameters::Dup, "p.u.", "D_\\mathrm{up}", "Droop gain below the reference frequency"},
              {RepccParameters::MVABase, "MVA", "S^\\mathrm{base}", "Component power base"},
              {RepccParameters::Vrefmax, "p.u.", "V_\\mathrm{ref}^{\\max}", "Maximum voltage reference"},
              {RepccParameters::Vrefmin, "p.u.", "V_\\mathrm{ref}^{\\min}", "Minimum voltage reference"},
              {RepccParameters::Qrefmax, "p.u.", "Q_\\mathrm{ref}^{\\max}", "Maximum reactive-power reference"},
              {RepccParameters::Qrefmin, "p.u.", "Q_\\mathrm{ref}^{\\min}", "Minimum reactive-power reference"},
              {RepccParameters::dqrefmax, "p.u./s", "R_\\mathrm{Qref}^{\\max}", "Maximum rate of the reactive-power reference"},
              {RepccParameters::dqrefmin, "p.u./s", "R_\\mathrm{Qref}^{\\min}", "Minimum rate of the reactive-power reference"},
              {RepccParameters::qvrmax, "p.u./s", "R_\\mathrm{Q}^{\\max}", "Maximum rate of the reactive-power command"},
              {RepccParameters::qvrmin, "p.u./s", "R_\\mathrm{Q}^{\\min}", "Minimum rate of the reactive-power command"},
              {RepccParameters::dprmax, "p.u./s", "R_\\mathrm{Pref}^{\\max}", "Maximum rate of the plant active-power reference"},
              {RepccParameters::dprmin, "p.u./s", "R_\\mathrm{Pref}^{\\min}", "Minimum rate of the plant active-power reference"},
              {RepccParameters::pfmax, "p.u.", "\\mathrm{pf}^{\\max}", "Smallest power factor at positive reactive power"},
              {RepccParameters::pfmin, "p.u.", "\\mathrm{pf}^{\\min}", "Smallest power factor at negative reactive power"},
              {RepccParameters::Prmax, "p.u./s", "R_\\mathrm{P}^{\\max}", "Maximum rate of the active-power command"},
              {RepccParameters::Prmin, "p.u./s", "R_\\mathrm{P}^{\\min}", "Minimum rate of the active-power command"},
              {RepccParameters::PImax, "p.u.", "P_\\mathrm{PI}^{\\max}", "Maximum active-loop output"},
              {RepccParameters::PImin, "p.u.", "P_\\mathrm{PI}^{\\min}", "Minimum active-loop output"},
              {RepccParameters::Tc, "s", "T_\\mathrm{c}", "Reactive droop time constant"},
              {RepccParameters::Tfrz, "s", "T_\\mathrm{frz}", "Release delay of the frozen states"},
              {RepccParameters::Tfrq, "s", "T_\\mathrm{frq}", "Frequency filter time constant"},
              {RepccParameters::dfmax, "p.u.", "\\Delta f^{\\max}", "Maximum frequency error"},
              {RepccParameters::dfmin, "p.u.", "\\Delta f^{\\min}", "Minimum frequency error"},
              {RepccParameters::MSSFlag, "integer", "M_\\mathrm{MSS}", "Shunt switching flag"},
              {RepccParameters::QVFlag, "boolean", "s_\\mathrm{QV}", "Reactive loop flag"},
              {RepccParameters::Vfreq, "p.u.", "V^\\mathrm{freq}", "Voltage below which the frequency error is zero"},
              {RepccParameters::frmax, "p.u./s", "R_f^{\\max}", "Maximum rate of the measured frequency"},
              {RepccParameters::frmin, "p.u./s", "R_f^{\\min}", "Minimum rate of the measured frequency"},
          }},
          .buses          = {{
              {RepccBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {RepccSignalInputs::ir, "Branch current, real component, system base"},
              {RepccSignalInputs::ii, "Branch current, imaginary component, system base"},
              {RepccSignalInputs::p, "Branch active power, system base"},
              {RepccSignalInputs::q, "Branch reactive power, system base"},
              {RepccSignalInputs::freq, "Bus frequency"},
              {RepccSignalInputs::vaux, "Auxiliary voltage signal"},
              {RepccSignalInputs::qaux, "Auxiliary reactive-power signal, system base"},
              {RepccSignalInputs::paux, "Auxiliary active-power signal, system base"},
              {RepccSignalInputs::vref, "Voltage reference"},
              {RepccSignalInputs::qref, "Reactive-power reference, system base"},
              {RepccSignalInputs::qpratio, "Ratio of reactive to active power"},
              {RepccSignalInputs::pref, "Plant active-power reference, system base"},
              {RepccSignalInputs::freqref, "Frequency reference"},
          }},
          .outputs        = {{
              {RepccSignalOutputs::qext, "Reactive-power command"},
              {RepccSignalOutputs::pext, "Active-power command"},
          }},
          .monitors       = {{
              {RepccMonitorableVariables::qext, "p.u.", "Reactive-power command, system base"},
              {RepccMonitorableVariables::pext, "p.u.", "Active-power command, system base"},
              {RepccMonitorableVariables::vmeas, "p.u.", "Filtered compensated voltage"},
              {RepccMonitorableVariables::vreg, "p.u.", "Filtered regulated-bus voltage"},
              {RepccMonitorableVariables::qmeas, "p.u.", "Filtered reactive power, component base"},
              {RepccMonitorableVariables::pmeas, "p.u.", "Filtered active power, component base"},
              {RepccMonitorableVariables::fmeas, "p.u.", "Filtered frequency"},
          }},
          .initial_values = {{
              {RepccInitialValues::qext, "p.u.", "Reactive-power command"},
              {RepccInitialValues::pext, "p.u.", "Active-power command"},
              {RepccInitialValues::ir, "p.u.", "Branch current, real component"},
              {RepccInitialValues::ii, "p.u.", "Branch current, imaginary component"},
              {RepccInitialValues::p, "p.u.", "Branch active power"},
              {RepccInitialValues::q, "p.u.", "Branch reactive power"},
              {RepccInitialValues::freq, "p.u.", "Bus frequency"},
              {RepccInitialValues::vaux, "p.u.", "Auxiliary voltage signal"},
              {RepccInitialValues::qaux, "p.u.", "Auxiliary reactive-power signal"},
              {RepccInitialValues::paux, "p.u.", "Auxiliary active-power signal"},
              {RepccInitialValues::vref, "p.u.", "Voltage reference"},
              {RepccInitialValues::qref, "p.u.", "Reactive-power reference"},
              {RepccInitialValues::qpratio, "-", "Ratio of reactive to active power"},
              {RepccInitialValues::pref, "p.u.", "Plant active-power reference"},
              {RepccInitialValues::freqref, "p.u.", "Frequency reference"},
          }},
      };

      static_assert(REPCC_MANIFEST.complete());
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
