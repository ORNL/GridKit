/**
 * @file ReecbData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the REECB electrical-control model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Parameters for REECB.
      enum class ReecbParameters : size_t
      {
        mva,    ///< \f$S^\mathrm{base}\f$ Component power base [MVA]
        PfFlag, ///< \f$s_\mathrm{pf}\f$ Power-factor control selector: true = power-factor control, false = reactive-power control [boolean]
        VFlag,  ///< \f$s_V\f$ Voltage-reference selector under \f$s_Q=1\f$: true = cascaded Q-PI voltage command, false = direct external voltage reference [boolean]
        QFlag,  ///< \f$s_Q\f$ Reactive-path selector: true = Volt/VAr PI control, false = reactive-current lag [boolean]
        Pqflag, ///< \f$s_\mathrm{pq}\f$ Converter current-priority selector: true = P priority, false = Q priority [boolean]
        Trv,    ///< \f$T_\mathrm{rv}\f$ Voltage-measurement filter time constant [sec]
        Tp,     ///< \f$T_\mathrm{p}\f$ Electrical-power measurement filter time constant [sec]
        Vref0,  ///< \f$V^\mathrm{ref}\f$ Reactive-current-injection voltage reference [p.u.]
        Vdip,   ///< \f$V_\mathrm{dip}\f$ Low-voltage threshold for the voltage-band gate [p.u.]
        Vup,    ///< \f$V_\mathrm{up}\f$ High-voltage threshold for the voltage-band gate [p.u.]
        dbd1,   ///< \f$D_1^\mathrm{db}\f$ Lower voltage-error deadband threshold [p.u.]
        dbd2,   ///< \f$D_2^\mathrm{db}\f$ Upper voltage-error deadband threshold [p.u.]
        kqv,    ///< \f$K_\mathrm{qv}\f$ Reactive-current injection gain [p.u.]
        Iql1,   ///< \f$I_{q,\mathrm{inj}}^\min\f$ Minimum reactive-current injection on component base [p.u.]
        Iqh1,   ///< \f$I_{q,\mathrm{inj}}^\max\f$ Maximum reactive-current injection on component base [p.u.]
        Qmax,   ///< \f$Q^\max\f$ Maximum reactive-power control output on component base [p.u.]
        Qmin,   ///< \f$Q^\min\f$ Minimum reactive-power control output on component base [p.u.]
        Kqp,    ///< \f$K_\mathrm{qp}\f$ Reactive-power proportional gain [p.u.]
        Kqi,    ///< \f$K_\mathrm{qi}\f$ Reactive-power integral gain [p.u./s]
        Vmax,   ///< \f$V^\max\f$ Maximum voltage-control output [p.u.]
        Vmin,   ///< \f$V^\min\f$ Minimum voltage-control output [p.u.]
        Kvp,    ///< \f$K_\mathrm{vp}\f$ Voltage-control proportional gain [p.u.]
        Kvi,    ///< \f$K_\mathrm{vi}\f$ Voltage-control integral gain [p.u./s]
        Tiq,    ///< \f$T_\mathrm{iq}\f$ Reactive-current command lag time constant [sec]
        Tpord,  ///< \f$T_\mathrm{pord}\f$ Active-power order filter time constant [sec]
        dPmax,  ///< \f$R_P^\max\f$ Positive active-power ramp-rate limit on component base [p.u./s]
        dPmin,  ///< \f$R_P^\min\f$ Negative active-power ramp-rate limit on component base [p.u./s]
        Pmax,   ///< \f$P^\max\f$ Maximum active-power order limit on component base [p.u.]
        Pmin,   ///< \f$P^\min\f$ Minimum active-power order limit on component base [p.u.]
        Imax,   ///< \f$I^\max\f$ Maximum converter current on component base [p.u.]
      };

      /// Buses for the REECB electrical-control model.
      enum class ReecbBuses : size_t
      {
        bus, ///< \f$V_\mathrm{r},V_\mathrm{i}\f$ Required Known terminal-bus voltage [p.u.]
      };

      /// Signal inputs for the REECB electrical-control model.
      enum class ReecbSignalInputs : size_t
      {
        pe,     ///< \f$P_e\f$ Optional Known active-power feedback input on system base [p.u.]
        qgen,   ///< \f$Q^\mathrm{gen}\f$ Optional Known reactive-power feedback input on system base [p.u.]
        qext,   ///< \f$Q^\mathrm{ext}\f$ Optional Known Volt/VAr reference input: system-base reactive power [p.u.], or the terminal-voltage reference [p.u.] when \f$s_Q=1\f$ and \f$s_V=0\f$
        pfaref, ///< \f$\phi^\mathrm{ref}\f$ Optional Known power-factor angle-reference input [rad]
        pref,   ///< \f$P^\mathrm{ref}\f$ Optional Known active-power reference input on system base [p.u.]
      };

      /// Signal outputs for the REECB electrical-control model.
      enum class ReecbSignalOutputs : size_t
      {
        iqcmd, ///< \f$I_q^\mathrm{cmd}\f$ Optional Known reactive-current command output on system base [p.u.]
        ipcmd, ///< \f$I_p^\mathrm{cmd}\f$ Optional Known active-current command output on system base [p.u.]
      };

      /// Variables available through the monitor interface.
      enum class ReecbMonitorableVariables : size_t
      {
        iqcmd, ///< \f$I_q^\mathrm{cmd}\f$ Reactive-current command output on system base [p.u.]
        ipcmd, ///< \f$I_p^\mathrm{cmd}\f$ Active-current command output on system base [p.u.]
        vmeas, ///< \f$V^\mathrm{meas}\f$ Filtered terminal voltage [p.u.]
        pmeas, ///< \f$P^\mathrm{meas}\f$ Filtered electrical power on component base [p.u.]
      };

      /// Initial values for the REECB electrical-control model.
      enum class ReecbInitialValues : size_t
      {
        iqcmd,
        ipcmd,
        pe,
        qgen,
        qext,
        pfaref,
        pref,
        xpiq, ///< Reactive-power PI integrator state [p.u.]
        xpiv, ///< Voltage PI integrator state [p.u.]
      };

      /**
       * @brief Model data for REECB parameters, bus and signal ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Reecb
       */
      template <typename real_type, typename index_type>
      using ReecbData =
          ComponentData<real_type,
                        index_type,
                        ReecbParameters,
                        ReecbBuses,
                        ReecbSignalInputs,
                        ReecbSignalOutputs,
                        ReecbMonitorableVariables,
                        ReecbInitialValues>;

      /// Type of the manifest of the REECB data
      using ReecbManifest = ComponentManifest<ReecbParameters,
                                              ReecbBuses,
                                              ReecbSignalInputs,
                                              ReecbSignalOutputs,
                                              ReecbMonitorableVariables,
                                              ReecbInitialValues>;

      /// Units, symbols and descriptions of the REECB data
      inline constexpr ReecbManifest REECB_MANIFEST{
          .class_name     = "Reecb",
          .description    = "WECC renewable electrical-control model",
          .parameters     = {{
              {ReecbParameters::mva, "MVA", "S^\\mathrm{base}", "REECB component power base"},
              {ReecbParameters::PfFlag, "boolean", "s_\\mathrm{pf}", "Power-factor control selector"},
              {ReecbParameters::VFlag, "boolean", "s_V", "Voltage-reference selector when QFlag is enabled"},
              {ReecbParameters::QFlag, "boolean", "s_Q", "Reactive-path selector"},
              {ReecbParameters::Pqflag, "boolean", "s_\\mathrm{pq}", "Converter current-priority selector"},
              {ReecbParameters::Trv, "s", "T_\\mathrm{rv}", "Voltage-measurement filter time constant"},
              {ReecbParameters::Tp, "s", "T_\\mathrm{p}", "Electrical-power measurement filter time constant"},
              {ReecbParameters::Vref0, "p.u.", "V^\\mathrm{ref}", "Reactive-current-injection voltage reference"},
              {ReecbParameters::Vdip, "p.u.", "V_\\mathrm{dip}", "Low-voltage threshold for the voltage-band gate"},
              {ReecbParameters::Vup, "p.u.", "V_\\mathrm{up}", "High-voltage threshold for the voltage-band gate"},
              {ReecbParameters::dbd1, "p.u.", "D_1^\\mathrm{db}", "Lower deadband threshold for voltage-error response"},
              {ReecbParameters::dbd2, "p.u.", "D_2^\\mathrm{db}", "Upper deadband threshold for voltage-error response"},
              {ReecbParameters::kqv, "p.u.", "K_\\mathrm{qv}", "Reactive-current injection gain"},
              {ReecbParameters::Iql1, "p.u.", "I_{q,\\mathrm{inj}}^{\\min}", "Minimum reactive-current injection"},
              {ReecbParameters::Iqh1, "p.u.", "I_{q,\\mathrm{inj}}^{\\max}", "Maximum reactive-current injection"},
              {ReecbParameters::Qmax, "p.u.", "Q^{\\max}", "Maximum reactive-power control output"},
              {ReecbParameters::Qmin, "p.u.", "Q^{\\min}", "Minimum reactive-power control output"},
              {ReecbParameters::Kqp, "p.u.", "K_\\mathrm{qp}", "Reactive-power controller proportional gain"},
              {ReecbParameters::Kqi, "p.u./s", "K_\\mathrm{qi}", "Reactive-power controller integral gain"},
              {ReecbParameters::Vmax, "p.u.", "V^{\\max}", "Maximum voltage-control output"},
              {ReecbParameters::Vmin, "p.u.", "V^{\\min}", "Minimum voltage-control output"},
              {ReecbParameters::Kvp, "p.u.", "K_\\mathrm{vp}", "Voltage controller proportional gain"},
              {ReecbParameters::Kvi, "p.u./s", "K_\\mathrm{vi}", "Voltage controller integral gain"},
              {ReecbParameters::Tiq, "s", "T_\\mathrm{iq}", "Reactive-current command lag time constant"},
              {ReecbParameters::Tpord, "s", "T_\\mathrm{pord}", "Active-power order filter time constant"},
              {ReecbParameters::dPmax, "p.u./s", "R_P^{\\max}", "Positive active-power order ramp-rate limit"},
              {ReecbParameters::dPmin, "p.u./s", "R_P^{\\min}", "Negative active-power order ramp-rate limit"},
              {ReecbParameters::Pmax, "p.u.", "P^{\\max}", "Maximum active-power order"},
              {ReecbParameters::Pmin, "p.u.", "P^{\\min}", "Minimum active-power order"},
              {ReecbParameters::Imax, "p.u.", "I^{\\max}", "Maximum converter current"},
          }},
          .buses          = {{
              {ReecbBuses::bus, "Terminal-bus voltage"},
          }},
          .inputs         = {{
              {ReecbSignalInputs::pe, "Active-power feedback, system base"},
              {ReecbSignalInputs::qgen, "Reactive-power feedback, system base"},
              {ReecbSignalInputs::qext, "System-base reactive-power reference or terminal-voltage reference in direct-voltage mode"},
              {ReecbSignalInputs::pfaref, "Power-factor angle reference"},
              {ReecbSignalInputs::pref, "Active-power reference, system base"},
          }},
          .outputs        = {{
              {ReecbSignalOutputs::iqcmd, "Reactive-current command, system base"},
              {ReecbSignalOutputs::ipcmd, "Active-current command, system base"},
          }},
          .monitors       = {{
              {ReecbMonitorableVariables::iqcmd, "p.u.", "Reactive-current command output, system base"},
              {ReecbMonitorableVariables::ipcmd, "p.u.", "Active-current command output, system base"},
              {ReecbMonitorableVariables::vmeas, "p.u.", "Filtered terminal voltage"},
              {ReecbMonitorableVariables::pmeas, "p.u.", "Filtered electrical power, component base"},
          }},
          .initial_values = {{
              {ReecbInitialValues::iqcmd, "p.u.", "Initial reactive-current command on system base"},
              {ReecbInitialValues::ipcmd, "p.u.", "Initial active-current command on system base"},
              {ReecbInitialValues::pe, "p.u.", "Electrical active power on system base"},
              {ReecbInitialValues::qgen, "p.u.", "Electrical reactive power on system base"},
              {ReecbInitialValues::qext, "p.u.", "System-base reactive-power reference or terminal-voltage reference in direct-voltage mode"},
              {ReecbInitialValues::pfaref, "rad", "Power-factor angle reference"},
              {ReecbInitialValues::pref, "p.u.", "Active-power reference on system base"},
              {ReecbInitialValues::xpiq, "p.u.", "Reactive-power PI integrator state"},
              {ReecbInitialValues::xpiv, "p.u.", "Voltage PI integrator state"},
          }},
      };

      static_assert(REECB_MANIFEST.complete());
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
