/**
 * @file Indmot1pptrData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the INDMOT1PPTR load model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Parameter keys for the INDMOT1PPTR load model.
    enum class Indmot1pptrParameters : size_t
    {
      LF,     ///< \f$L_\mathrm{F}\f$ Ratio of initial active power to motor power base
      MBase,  ///< \f$S^\mathrm{base}\f$ Motor power base
      Rds,    ///< \f$R_{ds}\f$ Stator d-axis resistance
      Xds,    ///< \f$X'_{ds}\f$ Stator d-axis reactance
      Rqs,    ///< \f$R_{qs}\f$ Stator q-axis resistance
      Xqs,    ///< \f$X'_{qs}\f$ Stator q-axis reactance
      Xc,     ///< \f$X_c\f$ Capacitor reactance
      Xm,     ///< \f$X_m\f$ Magnetizing reactance
      n,      ///< \f$n\f$ Turns ratio of the auxiliary to the main stator winding
      H,      ///< \f$H\f$ Inertia constant
      Rr,     ///< \f$R_r\f$ Rotor resistance
      Xr,     ///< \f$X_r\f$ Rotor reactance
      Etrq,   ///< \f$E_\mathrm{trq}\f$ Load torque speed exponent
      Tv,     ///< \f$T_\mathrm{v}\f$ Voltage measurement time constant
      V1off,  ///< \f$V_\mathrm{1off}\f$ Voltage below which motors start to disconnect
      V2off,  ///< \f$V_\mathrm{2off}\f$ Voltage below which all motors are disconnected
      V1on,   ///< \f$V_\mathrm{1on}\f$ Voltage above which all motors are reconnected
      V2on,   ///< \f$V_\mathrm{2on}\f$ Voltage above which motors start to reconnect
      Frecon, ///< \f$F_\mathrm{recon}\f$ Fraction of the disconnected motors that reconnects
      Tdelay, ///< \f$T_\mathrm{delay}\f$ Disconnection time constant
      Vtd,    ///< \f$V_\mathrm{td}\f$ Voltage below which the disconnection time constant decreases to 0
      Trecon, ///< \f$T_\mathrm{recon}\f$ Reconnection time constant
    };

    /// Buses for the INDMOT1PPTR load model.
    enum class Indmot1pptrBuses : size_t
    {
      bus, ///< Terminal bus ID
    };

    /// Signal inputs for the INDMOT1PPTR load model.
    enum class Indmot1pptrSignalInputs : size_t
    {
      freq, ///< Optional bus frequency, absolute per unit signal ID
    };

    /// Signal outputs for the INDMOT1PPTR load model.
    enum class Indmot1pptrSignalOutputs : size_t
    {
    };

    /// Variables available through the monitor interface.
    enum class Indmot1pptrMonitorableVariables : size_t
    {
      ir,    ///< Terminal current, real component (system base)
      ii,    ///< Terminal current, imaginary component (system base)
      p,     ///< Active power into the bus (system base)
      q,     ///< Reactive power into the bus (system base)
      omega, ///< Speed deviation
      frac,  ///< Connected fraction of the motors
    };

    /// Initial values for the INDMOT1PPTR load model.
    enum class Indmot1pptrInitialValues : size_t
    {
      ir,         ///< Initial real terminal current into the bus on system base
      ii,         ///< Initial imaginary terminal current into the bus on system base
      in_service, ///< Initial service status
      freq,       ///< Bus frequency, absolute per unit
      speed,      ///< Speed deviation
    };

    /**
     * @brief Model data for INDMOT1PPTR: parameters, ports, and monitored variables.
     *
     * @tparam real_type Real parameter value type.
     * @tparam index_type Integer index type.
     *
     * @see Indmot1pptr
     */
    template <typename real_type, typename index_type>
    using Indmot1pptrData =
        ComponentData<real_type,
                      index_type,
                      Indmot1pptrParameters,
                      Indmot1pptrBuses,
                      Indmot1pptrSignalInputs,
                      Indmot1pptrSignalOutputs,
                      Indmot1pptrMonitorableVariables,
                      Indmot1pptrInitialValues>;

    /// Type of the manifest of the INDMOT1PPTR data
    using Indmot1pptrManifest = ComponentManifest<Indmot1pptrParameters,
                                                  Indmot1pptrBuses,
                                                  Indmot1pptrSignalInputs,
                                                  Indmot1pptrSignalOutputs,
                                                  Indmot1pptrMonitorableVariables,
                                                  Indmot1pptrInitialValues>;

    /// Units, symbols and descriptions of the INDMOT1PPTR data
    inline constexpr Indmot1pptrManifest INDMOT1PPTR_MANIFEST{
        .class_name     = "Indmot1pptr",
        .description    = "Single-phase induction motor load model with progressive tripping and reconnecting",
        .parameters     = {{
            {Indmot1pptrParameters::LF, "-", "L_\\mathrm{F}", "Ratio of initial active power to motor power base"},
            {Indmot1pptrParameters::MBase, "MVA", "S^\\mathrm{base}", "Motor power base"},
            {Indmot1pptrParameters::Rds, "p.u.", "R_{ds}", "Stator d-axis resistance"},
            {Indmot1pptrParameters::Xds, "p.u.", "X'_{ds}", "Stator d-axis reactance"},
            {Indmot1pptrParameters::Rqs, "p.u.", "R_{qs}", "Stator q-axis resistance"},
            {Indmot1pptrParameters::Xqs, "p.u.", "X'_{qs}", "Stator q-axis reactance"},
            {Indmot1pptrParameters::Xc, "p.u.", "X_c", "Capacitor reactance"},
            {Indmot1pptrParameters::Xm, "p.u.", "X_m", "Magnetizing reactance"},
            {Indmot1pptrParameters::n, "-", "n", "Turns ratio of the auxiliary to the main stator winding"},
            {Indmot1pptrParameters::H, "s", "H", "Inertia constant"},
            {Indmot1pptrParameters::Rr, "p.u.", "R_r", "Rotor resistance"},
            {Indmot1pptrParameters::Xr, "p.u.", "X_r", "Rotor reactance"},
            {Indmot1pptrParameters::Etrq, "-", "E_\\mathrm{trq}", "Load torque speed exponent"},
            {Indmot1pptrParameters::Tv, "s", "T_\\mathrm{v}", "Voltage measurement time constant"},
            {Indmot1pptrParameters::V1off, "p.u.", "V_\\mathrm{1off}", "Voltage below which motors start to disconnect"},
            {Indmot1pptrParameters::V2off, "p.u.", "V_\\mathrm{2off}", "Voltage below which all motors are disconnected"},
            {Indmot1pptrParameters::V1on, "p.u.", "V_\\mathrm{1on}", "Voltage above which all motors are reconnected"},
            {Indmot1pptrParameters::V2on, "p.u.", "V_\\mathrm{2on}", "Voltage above which motors start to reconnect"},
            {Indmot1pptrParameters::Frecon, "-", "F_\\mathrm{recon}", "Fraction of the disconnected motors that reconnects"},
            {Indmot1pptrParameters::Tdelay, "s", "T_\\mathrm{delay}", "Disconnection time constant"},
            {Indmot1pptrParameters::Vtd, "p.u.", "V_\\mathrm{td}", "Voltage below which the disconnection time constant decreases to 0"},
            {Indmot1pptrParameters::Trecon, "s", "T_\\mathrm{recon}", "Reconnection time constant"},
        }},
        .buses          = {{
            {Indmot1pptrBuses::bus, "Terminal bus"},
        }},
        .inputs         = {{
            {Indmot1pptrSignalInputs::freq, "Bus frequency, absolute per unit"},
        }},
        .outputs        = {},
        .monitors       = {{
            {Indmot1pptrMonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
            {Indmot1pptrMonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
            {Indmot1pptrMonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
            {Indmot1pptrMonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
            {Indmot1pptrMonitorableVariables::omega, "p.u.", "Speed deviation"},
            {Indmot1pptrMonitorableVariables::frac, "-", "Connected fraction of the motors"},
        }},
        .initial_values = {{
            {Indmot1pptrInitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
            {Indmot1pptrInitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
            {Indmot1pptrInitialValues::in_service, "boolean", "Initial service status"},
            {Indmot1pptrInitialValues::freq, "p.u.", "Bus frequency, absolute per unit"},
            {Indmot1pptrInitialValues::speed, "p.u.", "Speed deviation"},
        }},
    };

    static_assert(INDMOT1PPTR_MANIFEST.complete());
  } // namespace PhasorDynamics
} // namespace GridKit
