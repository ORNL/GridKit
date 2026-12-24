/**
 * @file MotorwData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the MOTORW load model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Parameter keys for the MOTORW load model.
    enum class MotorwParameters : size_t
    {
      Mbase, ///< \f$S^\mathrm{base}\f$ Motor power base
      Ls,    ///< \f$L_s\f$ Synchronous reactance
      Lp,    ///< \f$L'\f$ Transient reactance
      Ra,    ///< \f$R_\mathrm{a}\f$ Stator resistance
      Tpo,   ///< \f$T'_\mathrm{po}\f$ Transient rotor time constant
      H,     ///< \f$H\f$ Inertia constant
      D,     ///< \f$D\f$ Mechanical power speed exponent
      Lpp,   ///< \f$L''\f$ Sub-transient reactance
      Tppo,  ///< \f$T''_\mathrm{po}\f$ Sub-transient rotor time constant
    };

    /// Buses for the MOTORW load model.
    enum class MotorwBuses : size_t
    {
      bus, ///< Terminal bus ID
    };

    /// Signal inputs for the MOTORW load model.
    enum class MotorwSignalInputs : size_t
    {
    };

    /// Signal outputs for the MOTORW load model.
    enum class MotorwSignalOutputs : size_t
    {
    };

    /// Variables available through the monitor interface.
    enum class MotorwMonitorableVariables : size_t
    {
      ir,    ///< Terminal current, real component (system base)
      ii,    ///< Terminal current, imaginary component (system base)
      p,     ///< Active power into the bus (system base)
      q,     ///< Reactive power into the bus (system base)
      omega, ///< Speed deviation
    };

    /// Initial values for the MOTORW load model.
    enum class MotorwInitialValues : size_t
    {
      ir,         ///< Initial real terminal current into the bus on system base
      ii,         ///< Initial imaginary terminal current into the bus on system base
      in_service, ///< Initial service status
      speed,      ///< Speed deviation
      bsh,        ///< Shunt susceptance on component base
    };

    /**
     * @brief Model data for MOTORW: parameters, ports, and monitored variables.
     *
     * @tparam real_type Real parameter value type.
     * @tparam index_type Integer index type.
     *
     * @see Motorw
     */
    template <typename real_type, typename index_type>
    using MotorwData =
        ComponentData<real_type,
                      index_type,
                      MotorwParameters,
                      MotorwBuses,
                      MotorwSignalInputs,
                      MotorwSignalOutputs,
                      MotorwMonitorableVariables,
                      MotorwInitialValues>;

    /// Type of the manifest of the MOTORW data
    using MotorwManifest = ComponentManifest<MotorwParameters,
                                             MotorwBuses,
                                             MotorwSignalInputs,
                                             MotorwSignalOutputs,
                                             MotorwMonitorableVariables,
                                             MotorwInitialValues>;

    /// Units, symbols and descriptions of the MOTORW data
    inline constexpr MotorwManifest MOTORW_MANIFEST{
        .class_name     = "Motorw",
        .description    = "Single- or double-cage induction motor load model without saturation",
        .parameters     = {{
            {MotorwParameters::Mbase, "MVA", "S^\\mathrm{base}", "Motor power base"},
            {MotorwParameters::Ls, "p.u.", "L_s", "Synchronous reactance"},
            {MotorwParameters::Lp, "p.u.", "L'", "Transient reactance"},
            {MotorwParameters::Ra, "p.u.", "R_\\mathrm{a}", "Stator resistance"},
            {MotorwParameters::Tpo, "s", "T'_\\mathrm{po}", "Transient rotor time constant"},
            {MotorwParameters::H, "s", "H", "Inertia constant"},
            {MotorwParameters::D, "-", "D", "Mechanical power speed exponent"},
            {MotorwParameters::Lpp, "p.u.", "L''", "Sub-transient reactance"},
            {MotorwParameters::Tppo, "s", "T''_\\mathrm{po}", "Sub-transient rotor time constant"},
        }},
        .buses          = {{
            {MotorwBuses::bus, "Terminal bus"},
        }},
        .inputs         = {},
        .outputs        = {},
        .monitors       = {{
            {MotorwMonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
            {MotorwMonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
            {MotorwMonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
            {MotorwMonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
            {MotorwMonitorableVariables::omega, "p.u.", "Speed deviation"},
        }},
        .initial_values = {{
            {MotorwInitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
            {MotorwInitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
            {MotorwInitialValues::in_service, "boolean", "Initial service status"},
            {MotorwInitialValues::speed, "p.u.", "Speed deviation"},
            {MotorwInitialValues::bsh, "p.u.", "Shunt susceptance on component base"},
        }},
    };

    static_assert(MOTORW_MANIFEST.complete());
  } // namespace PhasorDynamics
} // namespace GridKit
