/**
 * @file RepcaData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the REPCA plant-control model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Parameter keys for `Repca`.
      enum class RepcaParameters : size_t
      {
        mva,       ///< \f$S^\mathrm{base}\f$ Component power base [MVA]
        VcompFlag, ///< \f$s_\mathrm{comp}\f$ Voltage-compensation selector [boolean]
        RefFlag,   ///< \f$s_\mathrm{ref}\f$ Reactive-loop reference selector [boolean]
        Freqflag,  ///< \f$s_\mathrm{freq}\f$ Active-power output selector [boolean]
        Tfltr,     ///< \f$T_\mathrm{fltr}\f$ Voltage and reactive-power filter time constant [sec]
        Vfrz,      ///< \f$V^\mathrm{frz}\f$ Reactive-power PI freeze threshold [p.u.]
        Rc,        ///< \f$R_c\f$ Line-drop resistance on component base [p.u.]
        Xc,        ///< \f$X_c\f$ Line-drop reactance on component base [p.u.]
        Kc,        ///< \f$K_c\f$ Reactive-current compensation gain [p.u.]
        dbdlow,    ///< \f$D_\mathrm{bd1}\f$ Lower reactive-loop deadband threshold [p.u.]
        dbdupper,  ///< \f$D_\mathrm{bd2}\f$ Upper reactive-loop deadband threshold [p.u.]
        emax,      ///< \f$e^{\max}\f$ Maximum reactive-loop error [p.u.]
        emin,      ///< \f$e^{\min}\f$ Minimum reactive-loop error [p.u.]
        Kp,        ///< \f$K_\mathrm{p}\f$ Reactive-power proportional gain [p.u.]
        Ki,        ///< \f$K_\mathrm{i}\f$ Reactive-power integral gain [p.u./s]
        Qmax,      ///< \f$Q^{\max}\f$ Maximum reactive-power command on component base [p.u.]
        Qmin,      ///< \f$Q^{\min}\f$ Minimum reactive-power command on component base [p.u.]
        Tft,       ///< \f$T_\mathrm{ft}\f$ Reactive-command lead time constant [sec]
        Tfv,       ///< \f$T_\mathrm{fv}\f$ Reactive-command lag time constant [sec]
        Tp,        ///< \f$T_\mathrm{p}\f$ Active-power measurement filter time constant [sec]
        fdbd1,     ///< \f$D_\mathrm{bd1}^{f}\f$ Lower frequency-error deadband threshold [p.u.]
        fdbd2,     ///< \f$D_\mathrm{bd2}^{f}\f$ Upper frequency-error deadband threshold [p.u.]
        Ddn,       ///< \f$D_\mathrm{dn}\f$ Down-regulation (overfrequency) gain [p.u./p.u.]
        Dup,       ///< \f$D_\mathrm{up}\f$ Up-regulation (underfrequency) gain [p.u./p.u.]
        femax,     ///< \f$e_P^{\max}\f$ Maximum active-power error [p.u.]
        femin,     ///< \f$e_P^{\min}\f$ Minimum active-power error [p.u.]
        Kpg,       ///< \f$K_\mathrm{pg}\f$ Active-power proportional gain [p.u.]
        Kig,       ///< \f$K_\mathrm{ig}\f$ Active-power integral gain [p.u./s]
        Pmax,      ///< \f$P^{\max}\f$ Maximum active-power command on component base [p.u.]
        Pmin,      ///< \f$P^{\min}\f$ Minimum active-power command on component base [p.u.]
        Tlag,      ///< \f$T_\mathrm{lag}\f$ Active-power command lag time constant [sec]
      };

      /// Buses for `Repca`.
      enum class RepcaBuses : size_t
      {
        bus, ///< \f$V_\mathrm{r},V_\mathrm{i}\f$ Required Known regulated-bus voltage [p.u.]
      };

      /// Signal inputs for the `Repca`.
      enum class RepcaSignalInputs : size_t
      {
        ir,      ///< \f$I_\mathrm{r}\f$ Required Known branch-current real input on system base [p.u.]
        ii,      ///< \f$I_\mathrm{i}\f$ Required Known branch-current imaginary input on system base [p.u.]
        p,       ///< \f$P\f$ Required Known branch active-power input on system base [p.u.]
        q,       ///< \f$Q\f$ Required Known branch reactive-power input on system base [p.u.]
        freq,    ///< \f$f\f$ Optional Known frequency input [p.u.]
        vref,    ///< \f$V^\mathrm{ref}\f$ Optional Known voltage-reference input [p.u.]
        pref,    ///< \f$P_\mathrm{plant}^\mathrm{ref}\f$ Optional Known plant active-power reference on system base [p.u.]
        qref,    ///< \f$Q^\mathrm{ref}\f$ Optional Known reactive-power reference on system base [p.u.]
        freqref, ///< \f$f^\mathrm{ref}\f$ Optional Known frequency-reference input [p.u.]
      };

      /// Signal outputs for `Repca`.
      enum class RepcaSignalOutputs : size_t
      {
        qext, ///< \f$Q^\mathrm{ext}\f$ Optional Known reactive-power command output on system base [p.u.]
        pext, ///< \f$P^\mathrm{ext}\f$ Optional Known active-power command output on system base [p.u.]
      };

      /// Variables available through the monitor interface.
      enum class RepcaMonitorableVariables : size_t
      {
        qext,  ///< \f$Q^\mathrm{ext}\f$ Reactive-power command output on system base [p.u.]
        pext,  ///< \f$P^\mathrm{ext}\f$ Active-power command output on system base [p.u.]
        vmeas, ///< \f$V^\mathrm{meas}\f$ Filtered regulated voltage [p.u.]
        qmeas, ///< \f$Q^\mathrm{meas}\f$ Filtered reactive-power signal on component base [p.u.]
        pmeas, ///< \f$P^\mathrm{meas}\f$ Filtered active-power signal on component base [p.u.]
      };

      /// Initial values for `Repca`.
      enum class RepcaInitialValues : size_t
      {
        qext,
        pext,
        ir,
        ii,
        p,
        q,
        freq,
        vref,
        pref,
        qref,
        freqref,
        xqpi, ///< Reactive PI integrator state [p.u.]
        xppi, ///< Active PI integrator state [p.u.]
      };

      /**
       * @brief Model data for REPCA parameters, bus and signal ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Repca
       */
      template <typename real_type, typename index_type>
      using RepcaData =
          ComponentData<real_type,
                        index_type,
                        RepcaParameters,
                        RepcaBuses,
                        RepcaSignalInputs,
                        RepcaSignalOutputs,
                        RepcaMonitorableVariables,
                        RepcaInitialValues>;

      /// Type of the manifest of the REPCA data
      using RepcaManifest = ComponentManifest<RepcaParameters,
                                              RepcaBuses,
                                              RepcaSignalInputs,
                                              RepcaSignalOutputs,
                                              RepcaMonitorableVariables,
                                              RepcaInitialValues>;

      /// Units, symbols and descriptions of the REPCA data
      inline constexpr RepcaManifest REPCA_MANIFEST{
          .class_name     = "Repca",
          .description    = "WECC renewable energy plant controller",
          .parameters     = {{
              {RepcaParameters::mva, "MVA", "S^\\mathrm{base}", "REPCA component power base"},
              {RepcaParameters::VcompFlag, "boolean", "s_\\mathrm{comp}", "Voltage-compensation selector"},
              {RepcaParameters::RefFlag, "boolean", "s_\\mathrm{ref}", "Reactive-loop reference selector"},
              {RepcaParameters::Freqflag, "boolean", "s_\\mathrm{freq}", "Active-power output selector"},
              {RepcaParameters::Tfltr, "s", "T_\\mathrm{fltr}", "Voltage and reactive-power filter time constant"},
              {RepcaParameters::Vfrz, "p.u.", "V^\\mathrm{frz}", "Reactive-power PI freeze-voltage threshold"},
              {RepcaParameters::Rc, "p.u.", "R_c", "Line-drop compensation resistance"},
              {RepcaParameters::Xc, "p.u.", "X_c", "Line-drop compensation reactance"},
              {RepcaParameters::Kc, "p.u.", "K_c", "Reactive-current compensation gain"},
              {RepcaParameters::dbdlow, "p.u.", "D_\\mathrm{bd1}", "Lower reactive-loop deadband threshold"},
              {RepcaParameters::dbdupper, "p.u.", "D_\\mathrm{bd2}", "Upper reactive-loop deadband threshold"},
              {RepcaParameters::emax, "p.u.", "e^{\\max}", "Upper limit on the signed reactive-loop error"},
              {RepcaParameters::emin, "p.u.", "e^{\\min}", "Lower limit on the signed reactive-loop error"},
              {RepcaParameters::Kp, "p.u.", "K_\\mathrm{p}", "Reactive-power controller proportional gain"},
              {RepcaParameters::Ki, "p.u./s", "K_\\mathrm{i}", "Reactive-power controller integral gain"},
              {RepcaParameters::Qmax, "p.u.", "Q^{\\max}", "Maximum reactive-power command"},
              {RepcaParameters::Qmin, "p.u.", "Q^{\\min}", "Minimum reactive-power command"},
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
              {RepcaParameters::Pmax, "p.u.", "P^{\\max}", "Maximum active-power command"},
              {RepcaParameters::Pmin, "p.u.", "P^{\\min}", "Minimum active-power command"},
              {RepcaParameters::Tlag, "s", "T_\\mathrm{lag}", "Active-power command lag time constant"},
          }},
          .buses          = {{
              {RepcaBuses::bus, "Regulated-bus voltage"},
          }},
          .inputs         = {{
              {RepcaSignalInputs::ir, "Branch-current real component on system base"},
              {RepcaSignalInputs::ii, "Branch-current imaginary component on system base"},
              {RepcaSignalInputs::p, "Branch active power on system base"},
              {RepcaSignalInputs::q, "Branch reactive power on system base"},
              {RepcaSignalInputs::freq, "Optional absolute frequency, defaults to 1.0 p.u."},
              {RepcaSignalInputs::vref, "Voltage-control reference"},
              {RepcaSignalInputs::pref, "Plant active-power reference on system base"},
              {RepcaSignalInputs::qref, "Reactive-power reference on system base"},
              {RepcaSignalInputs::freqref, "Absolute per-unit frequency reference"},
          }},
          .outputs        = {{
              {RepcaSignalOutputs::qext, "Reactive-power command on system base"},
              {RepcaSignalOutputs::pext, "Active-power command on system base"},
          }},
          .monitors       = {{
              {RepcaMonitorableVariables::qext, "p.u.", "Reactive-power command output, system base"},
              {RepcaMonitorableVariables::pext, "p.u.", "Active-power command output, system base"},
              {RepcaMonitorableVariables::vmeas, "p.u.", "Filtered regulated voltage"},
              {RepcaMonitorableVariables::qmeas, "p.u.", "Filtered reactive-power signal, component base"},
              {RepcaMonitorableVariables::pmeas, "p.u.", "Filtered active-power signal, component base"},
          }},
          .initial_values = {{
              {RepcaInitialValues::qext, "p.u.", "Initial reactive-power command on system base"},
              {RepcaInitialValues::pext, "p.u.", "Initial active-power command on system base"},
              {RepcaInitialValues::ir, "p.u.", "Real current on system base"},
              {RepcaInitialValues::ii, "p.u.", "Imaginary current on system base"},
              {RepcaInitialValues::p, "p.u.", "Active power on system base"},
              {RepcaInitialValues::q, "p.u.", "Reactive power on system base"},
              {RepcaInitialValues::freq, "p.u.", "Frequency"},
              {RepcaInitialValues::vref, "p.u.", "Voltage-control reference"},
              {RepcaInitialValues::pref, "p.u.", "Plant active-power reference on system base"},
              {RepcaInitialValues::qref, "p.u.", "Reactive-power reference on system base"},
              {RepcaInitialValues::freqref, "p.u.", "Absolute frequency reference"},
              {RepcaInitialValues::xqpi, "p.u.", "Reactive PI integrator state"},
              {RepcaInitialValues::xppi, "p.u.", "Active PI integrator state"},
          }},
      };

      static_assert(REPCA_MANIFEST.complete());
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
