/**
 * @file ReecbData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enumerations and manifest of the REECB electrical controller data.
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
      /// Parameters of a `Reecb`
      enum class ReecbParameters : size_t
      {
        mva,    ///< Component power base
        PfFlag, ///< Power-factor control selector
        VFlag,  ///< Voltage-reference selector when QFlag is enabled
        QFlag,  ///< Reactive-path selector
        Pqflag, ///< Converter current-priority selector
        Trv,    ///< Voltage-measurement filter time constant
        Tp,     ///< Electrical-power measurement filter time constant
        Vref0,  ///< Reactive-current-injection voltage reference
        Vdip,   ///< Low-voltage threshold for the voltage-band gate
        Vup,    ///< High-voltage threshold for the voltage-band gate
        dbd1,   ///< Lower deadband threshold for voltage-error response
        dbd2,   ///< Upper deadband threshold for voltage-error response
        kqv,    ///< Reactive-current injection gain
        Iql1,   ///< Minimum reactive-current injection on component base
        Iqh1,   ///< Maximum reactive-current injection on component base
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
      };

      /// Buses of a `Reecb`
      enum class ReecbBuses : size_t
      {
      };

      /// Signal inputs of a `Reecb`
      enum class ReecbSignalInputs : size_t
      {
        vt,     ///< Terminal voltage magnitude
        pe,     ///< Electrical active-power feedback on system base
        qgen,   ///< Reactive-power feedback on system base
        qext,   ///< Reactive-power reference on system base, or terminal-voltage reference in direct-voltage mode
        pfaref, ///< Power-factor angle reference
        pref,   ///< Active-power reference on system base
      };

      /// Signal outputs of a `Reecb`
      enum class ReecbSignalOutputs : size_t
      {
        iqcmd, ///< Reactive-current command on system base
        ipcmd, ///< Active-current command on system base
      };

      /// Monitorable variables of a `Reecb`
      enum class ReecbMonitorableVariables : size_t
      {
        iqcmd, ///< Reactive-current command on system base
        ipcmd, ///< Active-current command on system base
        vmeas, ///< Filtered terminal voltage
        pmeas, ///< Filtered electrical power on component base
      };

      /// Initial values of a `Reecb`
      enum class ReecbInitialValues : size_t
      {
        vt,     ///< Terminal voltage magnitude
        pe,     ///< Electrical active-power feedback on system base
        qgen,   ///< Reactive-power feedback on system base
        qext,   ///< Reactive-power reference on system base, or terminal-voltage reference in direct-voltage mode
        pfaref, ///< Power-factor angle reference
        pref,   ///< Active-power reference on system base
        iqcmd,  ///< Reactive-current command on system base
        ipcmd,  ///< Active-current command on system base
      };

      /// Type of the manifest of a `Reecb`
      using ReecbManifest = ComponentManifest<ReecbParameters,
                                              ReecbBuses,
                                              ReecbSignalInputs,
                                              ReecbSignalOutputs,
                                              ReecbMonitorableVariables,
                                              ReecbInitialValues>;

      /// Units, symbols and descriptions of a `Reecb`
      inline constexpr ReecbManifest REECB_MANIFEST{
          .class_name     = "Reecb",
          .description    = "WECC renewable electrical-control model",
          .parameters     = {{
              {ReecbParameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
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
              {ReecbParameters::Iql1, "p.u.", "I_{q,\\mathrm{inj}}^{\\min}", "Minimum reactive-current injection on component base"},
              {ReecbParameters::Iqh1, "p.u.", "I_{q,\\mathrm{inj}}^{\\max}", "Maximum reactive-current injection on component base"},
              {ReecbParameters::Qmax, "p.u.", "Q^{\\max}", "Maximum reactive-power control output on component base"},
              {ReecbParameters::Qmin, "p.u.", "Q^{\\min}", "Minimum reactive-power control output on component base"},
              {ReecbParameters::Kqp, "p.u.", "K_\\mathrm{qp}", "Reactive-power controller proportional gain"},
              {ReecbParameters::Kqi, "p.u./s", "K_\\mathrm{qi}", "Reactive-power controller integral gain"},
              {ReecbParameters::Vmax, "p.u.", "V^{\\max}", "Maximum voltage-control output"},
              {ReecbParameters::Vmin, "p.u.", "V^{\\min}", "Minimum voltage-control output"},
              {ReecbParameters::Kvp, "p.u.", "K_\\mathrm{vp}", "Voltage controller proportional gain"},
              {ReecbParameters::Kvi, "p.u./s", "K_\\mathrm{vi}", "Voltage controller integral gain"},
              {ReecbParameters::Tiq, "s", "T_\\mathrm{iq}", "Reactive-current command lag time constant"},
              {ReecbParameters::Tpord, "s", "T_\\mathrm{pord}", "Active-power order filter time constant"},
              {ReecbParameters::dPmax, "p.u./s", "R_P^{\\max}", "Positive active-power order ramp-rate limit on component base"},
              {ReecbParameters::dPmin, "p.u./s", "R_P^{\\min}", "Negative active-power order ramp-rate limit on component base"},
              {ReecbParameters::Pmax, "p.u.", "P^{\\max}", "Maximum active-power order on component base"},
              {ReecbParameters::Pmin, "p.u.", "P^{\\min}", "Minimum active-power order on component base"},
              {ReecbParameters::Imax, "p.u.", "I^{\\max}", "Maximum converter current on component base"},
          }},
          .buses          = {},
          .inputs         = {{
              {ReecbSignalInputs::vt, "Terminal voltage magnitude"},
              {ReecbSignalInputs::pe, "Electrical active-power feedback on system base"},
              {ReecbSignalInputs::qgen, "Reactive-power feedback on system base"},
              {ReecbSignalInputs::qext, "Reactive-power reference on system base, or terminal-voltage reference in direct-voltage mode"},
              {ReecbSignalInputs::pfaref, "Power-factor angle reference"},
              {ReecbSignalInputs::pref, "Active-power reference on system base"},
          }},
          .outputs        = {{
              {ReecbSignalOutputs::iqcmd, "Reactive-current command on system base"},
              {ReecbSignalOutputs::ipcmd, "Active-current command on system base"},
          }},
          .monitors       = {{
              {ReecbMonitorableVariables::iqcmd, "p.u.", "Reactive-current command on system base"},
              {ReecbMonitorableVariables::ipcmd, "p.u.", "Active-current command on system base"},
              {ReecbMonitorableVariables::vmeas, "p.u.", "Filtered terminal voltage"},
              {ReecbMonitorableVariables::pmeas, "p.u.", "Filtered electrical power on component base"},
          }},
          .initial_values = {{
              {ReecbInitialValues::vt, "p.u.", "Terminal voltage magnitude"},
              {ReecbInitialValues::pe, "p.u.", "Electrical active-power feedback on system base"},
              {ReecbInitialValues::qgen, "p.u.", "Reactive-power feedback on system base"},
              {ReecbInitialValues::qext, "p.u.", "Reactive-power reference on system base, or terminal-voltage reference in direct-voltage mode"},
              {ReecbInitialValues::pfaref, "rad", "Power-factor angle reference"},
              {ReecbInitialValues::pref, "p.u.", "Active-power reference on system base"},
              {ReecbInitialValues::iqcmd, "p.u.", "Reactive-current command on system base"},
              {ReecbInitialValues::ipcmd, "p.u.", "Active-current command on system base"},
          }},
      };

      static_assert(REECB_MANIFEST.complete());
    } // namespace Controller
  } // namespace Model
} // namespace GridKit
