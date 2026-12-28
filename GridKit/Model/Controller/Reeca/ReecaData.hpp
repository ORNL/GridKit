/**
 * @file ReecaData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enumerations and manifest of the REECA electrical controller data.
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
      /// Parameters of a `Reeca`
      enum class ReecaParameters : size_t
      {
        mva,    ///< Component power base
        PfFlag, ///< Power-factor control selector
        VFlag,  ///< Voltage-reference selector when QFlag is enabled
        QFlag,  ///< Reactive-path selector
        Pflag,  ///< Active-power reference speed selector
        Pqflag, ///< Converter current-priority selector
        Trv,    ///< Voltage-measurement filter time constant
        Tp,     ///< Electrical-power measurement filter time constant
        Vref0,  ///< Reactive-current-injection voltage reference
        Vref1,  ///< Voltage-command bias
        Vdip,   ///< Low-voltage threshold for the voltage-band gate
        Vup,    ///< High-voltage threshold for the voltage-band gate
        dbd1,   ///< Lower deadband threshold for voltage-error response
        dbd2,   ///< Upper deadband threshold for voltage-error response
        kqv,    ///< Reactive-current injection gain
        Iql1,   ///< Minimum reactive-current injection on component base
        Iqh1,   ///< Maximum reactive-current injection on component base
        Iqfrz,  ///< Reactive-current injection after a voltage dip, unused without Thld
        Thld,   ///< Delay of the reactive-current injection after a voltage dip, which is not supported
        Thld2,  ///< Delay of the active-current limit after a voltage dip, which is not supported
        Qmax,   ///< Maximum reactive-power control output on component base
        Qmin,   ///< Minimum reactive-power control output on component base
        Kqp,    ///< Reactive-power controller proportional gain
        Kqi,    ///< Reactive-power controller integral gain
        Vmax,   ///< Maximum voltage-control output
        Vmin,   ///< Minimum voltage-control output
        Kvp,    ///< Voltage controller proportional gain
        Kvi,    ///< Voltage controller integral gain
        Tiq,    ///< Reactive-current command lag time constant
        Tpord,  ///< Active-power order filter time constant
        dPmax,  ///< Positive active-power order ramp-rate limit on component base
        dPmin,  ///< Negative active-power order ramp-rate limit on component base
        Pmax,   ///< Maximum active-power order on component base
        Pmin,   ///< Minimum active-power order on component base
        Imax,   ///< Maximum converter current on component base
        Vq1,    ///< Voltage point 1 of the reactive-current limit
        Iq1,    ///< Current point 1 of the reactive-current limit
        Vq2,    ///< Voltage point 2 of the reactive-current limit
        Iq2,    ///< Current point 2 of the reactive-current limit
        Vq3,    ///< Voltage point 3 of the reactive-current limit
        Iq3,    ///< Current point 3 of the reactive-current limit
        Vq4,    ///< Voltage point 4 of the reactive-current limit
        Iq4,    ///< Current point 4 of the reactive-current limit
        Vp1,    ///< Voltage point 1 of the active-current limit
        Ip1,    ///< Current point 1 of the active-current limit
        Vp2,    ///< Voltage point 2 of the active-current limit
        Ip2,    ///< Current point 2 of the active-current limit
        Vp3,    ///< Voltage point 3 of the active-current limit
        Ip3,    ///< Current point 3 of the active-current limit
        Vp4,    ///< Voltage point 4 of the active-current limit
        Ip4,    ///< Current point 4 of the active-current limit
      };

      /// Buses of a `Reeca`
      enum class ReecaBuses : size_t
      {
      };

      /// Signal inputs of a `Reeca`
      enum class ReecaSignalInputs : size_t
      {
        vt,     ///< Terminal voltage magnitude
        pe,     ///< Electrical active-power feedback on system base
        qgen,   ///< Reactive-power feedback on system base
        qext,   ///< Reactive-power reference on system base, or terminal-voltage reference in direct-voltage mode
        pfaref, ///< Power-factor angle reference
        pref,   ///< Active-power reference on system base
        speed,  ///< Generator speed deviation
      };

      /// Signal outputs of a `Reeca`
      enum class ReecaSignalOutputs : size_t
      {
        iqcmd, ///< Reactive-current command on system base
        ipcmd, ///< Active-current command on system base
      };

      /// Monitorable variables of a `Reeca`
      enum class ReecaMonitorableVariables : size_t
      {
        iqcmd, ///< Reactive-current command on system base
        ipcmd, ///< Active-current command on system base
        vmeas, ///< Filtered terminal voltage
        pmeas, ///< Filtered electrical power on component base
      };

      /// Initial values of a `Reeca`
      enum class ReecaInitialValues : size_t
      {
        vt,     ///< Terminal voltage magnitude
        pe,     ///< Electrical active-power feedback on system base
        qgen,   ///< Reactive-power feedback on system base
        qext,   ///< Reactive-power reference on system base, or terminal-voltage reference in direct-voltage mode
        pfaref, ///< Power-factor angle reference
        pref,   ///< Active-power reference on system base
        speed,  ///< Generator speed deviation
        iqcmd,  ///< Reactive-current command on system base
        ipcmd,  ///< Active-current command on system base
      };

      /// Type of the manifest of a `Reeca`
      using ReecaManifest = ComponentManifest<ReecaParameters,
                                              ReecaBuses,
                                              ReecaSignalInputs,
                                              ReecaSignalOutputs,
                                              ReecaMonitorableVariables,
                                              ReecaInitialValues>;

      /// Units, symbols and descriptions of a `Reeca`
      inline constexpr ReecaManifest REECA_MANIFEST{
          .class_name     = "Reeca",
          .description    = "WECC renewable electrical-control model with voltage-dependent current limits",
          .parameters     = {{
              {ReecaParameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {ReecaParameters::PfFlag, "boolean", "s_\\mathrm{pf}", "Power-factor control selector"},
              {ReecaParameters::VFlag, "boolean", "s_V", "Voltage-reference selector when QFlag is enabled"},
              {ReecaParameters::QFlag, "boolean", "s_Q", "Reactive-path selector"},
              {ReecaParameters::Pflag, "boolean", "s_P", "Active-power reference speed selector"},
              {ReecaParameters::Pqflag, "boolean", "s_\\mathrm{pq}", "Converter current-priority selector"},
              {ReecaParameters::Trv, "s", "T_\\mathrm{rv}", "Voltage-measurement filter time constant"},
              {ReecaParameters::Tp, "s", "T_\\mathrm{p}", "Electrical-power measurement filter time constant"},
              {ReecaParameters::Vref0, "p.u.", "V^\\mathrm{ref}", "Reactive-current-injection voltage reference"},
              {ReecaParameters::Vref1, "p.u.", "V_1^\\mathrm{ref}", "Voltage-command bias"},
              {ReecaParameters::Vdip, "p.u.", "V_\\mathrm{dip}", "Low-voltage threshold for the voltage-band gate"},
              {ReecaParameters::Vup, "p.u.", "V_\\mathrm{up}", "High-voltage threshold for the voltage-band gate"},
              {ReecaParameters::dbd1, "p.u.", "D_1^\\mathrm{db}", "Lower deadband threshold for voltage-error response"},
              {ReecaParameters::dbd2, "p.u.", "D_2^\\mathrm{db}", "Upper deadband threshold for voltage-error response"},
              {ReecaParameters::kqv, "p.u.", "K_\\mathrm{qv}", "Reactive-current injection gain"},
              {ReecaParameters::Iql1, "p.u.", "I_{q,\\mathrm{inj}}^{\\min}", "Minimum reactive-current injection on component base"},
              {ReecaParameters::Iqh1, "p.u.", "I_{q,\\mathrm{inj}}^{\\max}", "Maximum reactive-current injection on component base"},
              {ReecaParameters::Iqfrz, "p.u.", "I_q^\\mathrm{frz}", "Reactive-current injection after a voltage dip, unused without Thld"},
              {ReecaParameters::Thld, "s", "T_\\mathrm{hld}", "Delay of the reactive-current injection after a voltage dip, which is not supported"},
              {ReecaParameters::Thld2, "s", "T_\\mathrm{hld2}", "Delay of the active-current limit after a voltage dip, which is not supported"},
              {ReecaParameters::Qmax, "p.u.", "Q^{\\max}", "Maximum reactive-power control output on component base"},
              {ReecaParameters::Qmin, "p.u.", "Q^{\\min}", "Minimum reactive-power control output on component base"},
              {ReecaParameters::Kqp, "p.u.", "K_\\mathrm{qp}", "Reactive-power controller proportional gain"},
              {ReecaParameters::Kqi, "p.u./s", "K_\\mathrm{qi}", "Reactive-power controller integral gain"},
              {ReecaParameters::Vmax, "p.u.", "V^{\\max}", "Maximum voltage-control output"},
              {ReecaParameters::Vmin, "p.u.", "V^{\\min}", "Minimum voltage-control output"},
              {ReecaParameters::Kvp, "p.u.", "K_\\mathrm{vp}", "Voltage controller proportional gain"},
              {ReecaParameters::Kvi, "p.u./s", "K_\\mathrm{vi}", "Voltage controller integral gain"},
              {ReecaParameters::Tiq, "s", "T_\\mathrm{iq}", "Reactive-current command lag time constant"},
              {ReecaParameters::Tpord, "s", "T_\\mathrm{pord}", "Active-power order filter time constant"},
              {ReecaParameters::dPmax, "p.u./s", "R_P^{\\max}", "Positive active-power order ramp-rate limit on component base"},
              {ReecaParameters::dPmin, "p.u./s", "R_P^{\\min}", "Negative active-power order ramp-rate limit on component base"},
              {ReecaParameters::Pmax, "p.u.", "P^{\\max}", "Maximum active-power order on component base"},
              {ReecaParameters::Pmin, "p.u.", "P^{\\min}", "Minimum active-power order on component base"},
              {ReecaParameters::Imax, "p.u.", "I^{\\max}", "Maximum converter current on component base"},
              {ReecaParameters::Vq1, "p.u.", "V_{q,1}", "Voltage point 1 of the reactive-current limit"},
              {ReecaParameters::Iq1, "p.u.", "I_{q,1}", "Current point 1 of the reactive-current limit"},
              {ReecaParameters::Vq2, "p.u.", "V_{q,2}", "Voltage point 2 of the reactive-current limit"},
              {ReecaParameters::Iq2, "p.u.", "I_{q,2}", "Current point 2 of the reactive-current limit"},
              {ReecaParameters::Vq3, "p.u.", "V_{q,3}", "Voltage point 3 of the reactive-current limit"},
              {ReecaParameters::Iq3, "p.u.", "I_{q,3}", "Current point 3 of the reactive-current limit"},
              {ReecaParameters::Vq4, "p.u.", "V_{q,4}", "Voltage point 4 of the reactive-current limit"},
              {ReecaParameters::Iq4, "p.u.", "I_{q,4}", "Current point 4 of the reactive-current limit"},
              {ReecaParameters::Vp1, "p.u.", "V_{p,1}", "Voltage point 1 of the active-current limit"},
              {ReecaParameters::Ip1, "p.u.", "I_{p,1}", "Current point 1 of the active-current limit"},
              {ReecaParameters::Vp2, "p.u.", "V_{p,2}", "Voltage point 2 of the active-current limit"},
              {ReecaParameters::Ip2, "p.u.", "I_{p,2}", "Current point 2 of the active-current limit"},
              {ReecaParameters::Vp3, "p.u.", "V_{p,3}", "Voltage point 3 of the active-current limit"},
              {ReecaParameters::Ip3, "p.u.", "I_{p,3}", "Current point 3 of the active-current limit"},
              {ReecaParameters::Vp4, "p.u.", "V_{p,4}", "Voltage point 4 of the active-current limit"},
              {ReecaParameters::Ip4, "p.u.", "I_{p,4}", "Current point 4 of the active-current limit"},
          }},
          .buses          = {},
          .inputs         = {{
              {ReecaSignalInputs::vt, "Terminal voltage magnitude"},
              {ReecaSignalInputs::pe, "Electrical active-power feedback on system base"},
              {ReecaSignalInputs::qgen, "Reactive-power feedback on system base"},
              {ReecaSignalInputs::qext, "Reactive-power reference on system base, or terminal-voltage reference in direct-voltage mode"},
              {ReecaSignalInputs::pfaref, "Power-factor angle reference"},
              {ReecaSignalInputs::pref, "Active-power reference on system base"},
              {ReecaSignalInputs::speed, "Generator speed deviation"},
          }},
          .outputs        = {{
              {ReecaSignalOutputs::iqcmd, "Reactive-current command on system base"},
              {ReecaSignalOutputs::ipcmd, "Active-current command on system base"},
          }},
          .monitors       = {{
              {ReecaMonitorableVariables::iqcmd, "p.u.", "Reactive-current command on system base"},
              {ReecaMonitorableVariables::ipcmd, "p.u.", "Active-current command on system base"},
              {ReecaMonitorableVariables::vmeas, "p.u.", "Filtered terminal voltage"},
              {ReecaMonitorableVariables::pmeas, "p.u.", "Filtered electrical power on component base"},
          }},
          .initial_values = {{
              {ReecaInitialValues::vt, "p.u.", "Terminal voltage magnitude"},
              {ReecaInitialValues::pe, "p.u.", "Electrical active-power feedback on system base"},
              {ReecaInitialValues::qgen, "p.u.", "Reactive-power feedback on system base"},
              {ReecaInitialValues::qext, "p.u.", "Reactive-power reference on system base, or terminal-voltage reference in direct-voltage mode"},
              {ReecaInitialValues::pfaref, "rad", "Power-factor angle reference"},
              {ReecaInitialValues::pref, "p.u.", "Active-power reference on system base"},
              {ReecaInitialValues::speed, "p.u.", "Generator speed deviation"},
              {ReecaInitialValues::iqcmd, "p.u.", "Reactive-current command on system base"},
              {ReecaInitialValues::ipcmd, "p.u.", "Active-current command on system base"},
          }},
      };

      static_assert(REECA_MANIFEST.complete());
    } // namespace Controller
  } // namespace Model
} // namespace GridKit
