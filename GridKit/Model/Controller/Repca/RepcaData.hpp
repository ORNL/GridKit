/**
 * @file RepcaData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enumerations and manifest of the REPCA plant controller data.
 */

#pragma once

#include <cstddef>

#include <GridKit/Model/ComponentManifest.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      /// Parameters of a `Repca`
      enum class RepcaParameters : size_t
      {
        mva,       ///< Component power base
        VcompFlag, ///< Voltage-compensation selector
        RefFlag,   ///< Reactive-loop reference selector
        Freqflag,  ///< Active-power output selector
        Tfltr,     ///< Voltage and reactive-power filter time constant
        Vfrz,      ///< Reactive-power PI freeze-voltage threshold
        Rc,        ///< Line-drop compensation resistance on component base
        Xc,        ///< Line-drop compensation reactance on component base
        Kc,        ///< Reactive-current compensation gain
        dbdlow,    ///< Lower reactive-loop deadband threshold
        dbdupper,  ///< Upper reactive-loop deadband threshold
        emax,      ///< Upper limit on the signed reactive-loop error
        emin,      ///< Lower limit on the signed reactive-loop error
        Kp,        ///< Reactive-power controller proportional gain
        Ki,        ///< Reactive-power controller integral gain
        Qmax,      ///< Maximum reactive-power command on component base
        Qmin,      ///< Minimum reactive-power command on component base
        Tft,       ///< Reactive-command lead time constant
        Tfv,       ///< Reactive-command lag time constant
        Tp,        ///< Active-power measurement filter time constant
        fdbd1,     ///< Lower frequency-error deadband threshold
        fdbd2,     ///< Upper frequency-error deadband threshold
        Ddn,       ///< Down-regulation (overfrequency) gain
        Dup,       ///< Up-regulation (underfrequency) gain
        femax,     ///< Upper limit on the signed active-power error
        femin,     ///< Lower limit on the signed active-power error
        Kpg,       ///< Active-power controller proportional gain
        Kig,       ///< Active-power controller integral gain
        Pmax,      ///< Maximum active-power command on component base
        Pmin,      ///< Minimum active-power command on component base
        Tlag,      ///< Active-power command lag time constant
      };

      /// Buses of a `Repca`
      enum class RepcaBuses : size_t
      {
      };

      /// Signal inputs of a `Repca`
      enum class RepcaSignalInputs : size_t
      {
        v,       ///< Regulated-bus voltage magnitude
        p,       ///< Branch active power on system base
        q,       ///< Branch reactive power on system base
        freq,    ///< Frequency
        vref,    ///< Voltage-control reference
        pref,    ///< Plant active-power reference on system base
        qref,    ///< Reactive-power reference on system base
        freqref, ///< Frequency reference
      };

      /// Signal outputs of a `Repca`
      enum class RepcaSignalOutputs : size_t
      {
        qext, ///< Reactive-power command on system base
        pext, ///< Active-power command on system base
      };

      /// Monitorable variables of a `Repca`
      enum class RepcaMonitorableVariables : size_t
      {
        qext,  ///< Reactive-power command on system base
        pext,  ///< Active-power command on system base
        vmeas, ///< Filtered regulated voltage
        qmeas, ///< Filtered reactive-power signal on component base
        pmeas, ///< Filtered active-power signal on component base
      };

      /// Initial values of a `Repca`
      enum class RepcaInitialValues : size_t
      {
        v,       ///< Regulated-bus voltage magnitude
        p,       ///< Branch active power on system base
        q,       ///< Branch reactive power on system base
        freq,    ///< Frequency
        vref,    ///< Voltage-control reference
        pref,    ///< Plant active-power reference on system base
        qref,    ///< Reactive-power reference on system base
        freqref, ///< Frequency reference
        qext,    ///< Reactive-power command on system base
        pext,    ///< Active-power command on system base
      };

      /// Type of the manifest of a `Repca`
      using RepcaManifest = ComponentManifest<RepcaParameters,
                                              RepcaBuses,
                                              RepcaSignalInputs,
                                              RepcaSignalOutputs,
                                              RepcaMonitorableVariables,
                                              RepcaInitialValues>;

      /// Units, symbols and descriptions of a `Repca`
      inline constexpr RepcaManifest REPCA_MANIFEST{
          .class_name     = "Repca",
          .description    = "WECC renewable energy plant controller",
          .parameters     = {{
              {RepcaParameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {RepcaParameters::VcompFlag, "boolean", "s_\\mathrm{comp}", "Voltage-compensation selector"},
              {RepcaParameters::RefFlag, "boolean", "s_\\mathrm{ref}", "Reactive-loop reference selector"},
              {RepcaParameters::Freqflag, "boolean", "s_\\mathrm{freq}", "Active-power output selector"},
              {RepcaParameters::Tfltr, "s", "T_\\mathrm{fltr}", "Voltage and reactive-power filter time constant"},
              {RepcaParameters::Vfrz, "p.u.", "V^\\mathrm{frz}", "Reactive-power PI freeze-voltage threshold"},
              {RepcaParameters::Rc, "p.u.", "R_c", "Line-drop compensation resistance on component base"},
              {RepcaParameters::Xc, "p.u.", "X_c", "Line-drop compensation reactance on component base"},
              {RepcaParameters::Kc, "p.u.", "K_c", "Reactive-current compensation gain"},
              {RepcaParameters::dbdlow, "p.u.", "D_\\mathrm{bd1}", "Lower reactive-loop deadband threshold"},
              {RepcaParameters::dbdupper, "p.u.", "D_\\mathrm{bd2}", "Upper reactive-loop deadband threshold"},
              {RepcaParameters::emax, "p.u.", "e^{\\max}", "Upper limit on the signed reactive-loop error"},
              {RepcaParameters::emin, "p.u.", "e^{\\min}", "Lower limit on the signed reactive-loop error"},
              {RepcaParameters::Kp, "p.u.", "K_\\mathrm{p}", "Reactive-power controller proportional gain"},
              {RepcaParameters::Ki, "p.u./s", "K_\\mathrm{i}", "Reactive-power controller integral gain"},
              {RepcaParameters::Qmax, "p.u.", "Q^{\\max}", "Maximum reactive-power command on component base"},
              {RepcaParameters::Qmin, "p.u.", "Q^{\\min}", "Minimum reactive-power command on component base"},
              {RepcaParameters::Tft, "s", "T_\\mathrm{ft}", "Reactive-command lead time constant"},
              {RepcaParameters::Tfv, "s", "T_\\mathrm{fv}", "Reactive-command lag time constant"},
              {RepcaParameters::Tp, "s", "T_\\mathrm{p}", "Active-power measurement filter time constant"},
              {RepcaParameters::fdbd1, "p.u.", "D_\\mathrm{bd1}^{f}", "Lower frequency-error deadband threshold"},
              {RepcaParameters::fdbd2, "p.u.", "D_\\mathrm{bd2}^{f}", "Upper frequency-error deadband threshold"},
              {RepcaParameters::Ddn, "p.u./p.u.", "D_\\mathrm{dn}", "Down-regulation (overfrequency) gain"},
              {RepcaParameters::Dup, "p.u./p.u.", "D_\\mathrm{up}", "Up-regulation (underfrequency) gain"},
              {RepcaParameters::femax, "p.u.", "e_P^{\\max}", "Upper limit on the signed active-power error"},
              {RepcaParameters::femin, "p.u.", "e_P^{\\min}", "Lower limit on the signed active-power error"},
              {RepcaParameters::Kpg, "p.u.", "K_\\mathrm{pg}", "Active-power controller proportional gain"},
              {RepcaParameters::Kig, "p.u./s", "K_\\mathrm{ig}", "Active-power controller integral gain"},
              {RepcaParameters::Pmax, "p.u.", "P^{\\max}", "Maximum active-power command on component base"},
              {RepcaParameters::Pmin, "p.u.", "P^{\\min}", "Minimum active-power command on component base"},
              {RepcaParameters::Tlag, "s", "T_\\mathrm{lag}", "Active-power command lag time constant"},
          }},
          .buses          = {},
          .inputs         = {{
              {RepcaSignalInputs::v, "Regulated-bus voltage magnitude"},
              {RepcaSignalInputs::p, "Branch active power on system base"},
              {RepcaSignalInputs::q, "Branch reactive power on system base"},
              {RepcaSignalInputs::freq, "Frequency"},
              {RepcaSignalInputs::vref, "Voltage-control reference"},
              {RepcaSignalInputs::pref, "Plant active-power reference on system base"},
              {RepcaSignalInputs::qref, "Reactive-power reference on system base"},
              {RepcaSignalInputs::freqref, "Frequency reference"},
          }},
          .outputs        = {{
              {RepcaSignalOutputs::qext, "Reactive-power command on system base"},
              {RepcaSignalOutputs::pext, "Active-power command on system base"},
          }},
          .monitors       = {{
              {RepcaMonitorableVariables::qext, "p.u.", "Reactive-power command on system base"},
              {RepcaMonitorableVariables::pext, "p.u.", "Active-power command on system base"},
              {RepcaMonitorableVariables::vmeas, "p.u.", "Filtered regulated voltage"},
              {RepcaMonitorableVariables::qmeas, "p.u.", "Filtered reactive-power signal on component base"},
              {RepcaMonitorableVariables::pmeas, "p.u.", "Filtered active-power signal on component base"},
          }},
          .initial_values = {{
              {RepcaInitialValues::v, "p.u.", "Regulated-bus voltage magnitude"},
              {RepcaInitialValues::p, "p.u.", "Branch active power on system base"},
              {RepcaInitialValues::q, "p.u.", "Branch reactive power on system base"},
              {RepcaInitialValues::freq, "p.u.", "Frequency"},
              {RepcaInitialValues::vref, "p.u.", "Voltage-control reference"},
              {RepcaInitialValues::pref, "p.u.", "Plant active-power reference on system base"},
              {RepcaInitialValues::qref, "p.u.", "Reactive-power reference on system base"},
              {RepcaInitialValues::freqref, "p.u.", "Frequency reference"},
              {RepcaInitialValues::qext, "p.u.", "Reactive-power command on system base"},
              {RepcaInitialValues::pext, "p.u.", "Active-power command on system base"},
          }},
      };

      static_assert(REPCA_MANIFEST.complete());
    } // namespace Controller
  } // namespace Model
} // namespace GridKit
