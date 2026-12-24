/**
 * @file MotorcData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the MOTORC load model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Parameter keys for the MOTORC load model.
    enum class MotorcParameters : size_t
    {
      Rds,    ///< \f$R_{ds}\f$ Stator d-axis resistance
      Rqs,    ///< \f$R_{qs}\f$ Stator q-axis resistance
      Xm,     ///< \f$X_m\f$ Magnetizing reactance
      Xc,     ///< \f$X_c\f$ Capacitor reactance
      Xds,    ///< \f$X'_{ds}\f$ Stator d-axis reactance
      Xqs,    ///< \f$X'_{qs}\f$ Stator q-axis reactance
      Xr,     ///< \f$X_r\f$ Rotor reactance
      Tpo,    ///< \f$T'_o\f$ Rotor time constant
      H,      ///< \f$H\f$ Inertia constant
      D,      ///< \f$D\f$ Mechanical power speed exponent
      Asat,   ///< \f$A_\mathrm{sat}\f$ Saturation gain
      Bsat,   ///< \f$B_\mathrm{sat}\f$ Saturation threshold
      n,      ///< \f$n\f$ Turns ratio of the auxiliary to the main stator winding
      Vc1off, ///< \f$V_\mathrm{c1off}\f$ Voltage below which contactors start to open
      Vc2off, ///< \f$V_\mathrm{c2off}\f$ Voltage below which all contactors are open
      Vc1on,  ///< \f$V_\mathrm{c1on}\f$ Voltage above which all contactors are closed
      Vc2on,  ///< \f$V_\mathrm{c2on}\f$ Voltage above which contactors start to close
      Fuvr,   ///< \f$F_\mathrm{uvr}\f$ Fraction of motors with undervoltage relays
      Tv,     ///< \f$T_\mathrm{v}\f$ Voltage measurement time constant
      MBase,  ///< \f$S^\mathrm{base}\f$ Motor power base
    };

    /// Buses for the MOTORC load model.
    enum class MotorcBuses : size_t
    {
      bus, ///< Terminal bus ID
    };

    /// Signal inputs for the MOTORC load model.
    enum class MotorcSignalInputs : size_t
    {
      freq, ///< Optional bus frequency, absolute per unit signal ID
    };

    /// Signal outputs for the MOTORC load model.
    enum class MotorcSignalOutputs : size_t
    {
    };

    /// Variables available through the monitor interface.
    enum class MotorcMonitorableVariables : size_t
    {
      ir,    ///< Terminal current, real component (system base)
      ii,    ///< Terminal current, imaginary component (system base)
      p,     ///< Active power into the bus (system base)
      q,     ///< Reactive power into the bus (system base)
      omega, ///< Speed deviation
      kcon,  ///< Connected fraction of the motors ($k_\mathrm{con}$)
    };

    /// Initial values for the MOTORC load model.
    enum class MotorcInitialValues : size_t
    {
      ir,         ///< Initial real terminal current into the bus on system base
      ii,         ///< Initial imaginary terminal current into the bus on system base
      in_service, ///< Initial service status
      freq,       ///< Bus frequency, absolute per unit
      speed,      ///< Speed deviation
      psi,        ///< Rotor flux magnitude
    };

    /**
     * @brief Model data for MOTORC: parameters, ports, and monitored variables.
     *
     * @tparam real_type Real parameter value type.
     * @tparam index_type Integer index type.
     *
     * @see Motorc
     */
    template <typename real_type, typename index_type>
    using MotorcData =
        ComponentData<real_type,
                      index_type,
                      MotorcParameters,
                      MotorcBuses,
                      MotorcSignalInputs,
                      MotorcSignalOutputs,
                      MotorcMonitorableVariables,
                      MotorcInitialValues>;

    /// Type of the manifest of the MOTORC data
    using MotorcManifest = ComponentManifest<MotorcParameters,
                                             MotorcBuses,
                                             MotorcSignalInputs,
                                             MotorcSignalOutputs,
                                             MotorcMonitorableVariables,
                                             MotorcInitialValues>;

    /// Units, symbols and descriptions of the MOTORC data
    inline constexpr MotorcManifest MOTORC_MANIFEST{
        .class_name     = "Motorc",
        .description    = "Single-phase induction motor load model with contactors",
        .parameters     = {{
            {MotorcParameters::Rds, "p.u.", "R_{ds}", "Stator d-axis resistance"},
            {MotorcParameters::Rqs, "p.u.", "R_{qs}", "Stator q-axis resistance"},
            {MotorcParameters::Xm, "p.u.", "X_m", "Magnetizing reactance"},
            {MotorcParameters::Xc, "p.u.", "X_c", "Capacitor reactance"},
            {MotorcParameters::Xds, "p.u.", "X'_{ds}", "Stator d-axis reactance"},
            {MotorcParameters::Xqs, "p.u.", "X'_{qs}", "Stator q-axis reactance"},
            {MotorcParameters::Xr, "p.u.", "X_r", "Rotor reactance"},
            {MotorcParameters::Tpo, "s", "T'_o", "Rotor time constant"},
            {MotorcParameters::H, "s", "H", "Inertia constant"},
            {MotorcParameters::D, "-", "D", "Mechanical power speed exponent"},
            {MotorcParameters::Asat, "p.u.", "A_\\mathrm{sat}", "Saturation gain"},
            {MotorcParameters::Bsat, "p.u.", "B_\\mathrm{sat}", "Saturation threshold"},
            {MotorcParameters::n, "-", "n", "Turns ratio of the auxiliary to the main stator winding"},
            {MotorcParameters::Vc1off, "p.u.", "V_\\mathrm{c1off}", "Voltage below which contactors start to open"},
            {MotorcParameters::Vc2off, "p.u.", "V_\\mathrm{c2off}", "Voltage below which all contactors are open"},
            {MotorcParameters::Vc1on, "p.u.", "V_\\mathrm{c1on}", "Voltage above which all contactors are closed"},
            {MotorcParameters::Vc2on, "p.u.", "V_\\mathrm{c2on}", "Voltage above which contactors start to close"},
            {MotorcParameters::Fuvr, "-", "F_\\mathrm{uvr}", "Fraction of motors with undervoltage relays"},
            {MotorcParameters::Tv, "s", "T_\\mathrm{v}", "Voltage measurement time constant"},
            {MotorcParameters::MBase, "MVA", "S^\\mathrm{base}", "Motor power base"},
        }},
        .buses          = {{
            {MotorcBuses::bus, "Terminal bus"},
        }},
        .inputs         = {{
            {MotorcSignalInputs::freq, "Bus frequency, absolute per unit"},
        }},
        .outputs        = {},
        .monitors       = {{
            {MotorcMonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
            {MotorcMonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
            {MotorcMonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
            {MotorcMonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
            {MotorcMonitorableVariables::omega, "p.u.", "Speed deviation"},
            {MotorcMonitorableVariables::kcon, "-", "Connected fraction of the motors, $k_\\mathrm{con}$"},
        }},
        .initial_values = {{
            {MotorcInitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
            {MotorcInitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
            {MotorcInitialValues::in_service, "boolean", "Initial service status"},
            {MotorcInitialValues::freq, "p.u.", "Bus frequency, absolute per unit"},
            {MotorcInitialValues::speed, "p.u.", "Speed deviation"},
            {MotorcInitialValues::psi, "p.u.", "Rotor flux magnitude"},
        }},
    };

    static_assert(MOTORC_MANIFEST.complete());
  } // namespace PhasorDynamics
} // namespace GridKit
