/**
 * @file MotorcmpData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the MOTORCMP load model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Parameter keys for the MOTORCMP load model.
    enum class MotorcmpParameters : size_t
    {
      Lfm,  ///< \f$L_\mathrm{fm}\f$ Ratio of initial active power to motor power base
      Ra,   ///< \f$R_\mathrm{a}\f$ Stator resistance
      Ls,   ///< \f$L_s\f$ Synchronous reactance
      Lp,   ///< \f$L'\f$ Transient reactance
      Lpp,  ///< \f$L''\f$ Sub-transient reactance
      Tpo,  ///< \f$T'_\mathrm{po}\f$ Transient rotor time constant
      Tppo, ///< \f$T''_\mathrm{po}\f$ Sub-transient rotor time constant
      H,    ///< \f$H\f$ Inertia constant
      Etrq, ///< \f$E_\mathrm{trq}\f$ Load torque speed exponent
      Ftr1, ///< \f$F_\mathrm{tr1}\f$ Fraction of the motor tripped by the first undervoltage stage
      Ftr2, ///< \f$F_\mathrm{tr2}\f$ Fraction of the motor tripped by the second undervoltage stage
    };

    /// Buses for the MOTORCMP load model.
    enum class MotorcmpBuses : size_t
    {
      bus, ///< Terminal bus ID
    };

    /// Signal inputs for the MOTORCMP load model.
    enum class MotorcmpSignalInputs : size_t
    {
    };

    /// Signal outputs for the MOTORCMP load model.
    enum class MotorcmpSignalOutputs : size_t
    {
    };

    /// Variables available through the monitor interface.
    enum class MotorcmpMonitorableVariables : size_t
    {
      ir,    ///< Terminal current, real component (system base)
      ii,    ///< Terminal current, imaginary component (system base)
      p,     ///< Active power into the bus (system base)
      q,     ///< Reactive power into the bus (system base)
      omega, ///< Speed deviation
    };

    /// Initial values for the MOTORCMP load model.
    enum class MotorcmpInitialValues : size_t
    {
      ir,         ///< Initial real terminal current into the bus on system base
      ii,         ///< Initial imaginary terminal current into the bus on system base
      in_service, ///< Initial service status
      speed,      ///< Speed deviation
      bsh,        ///< Shunt susceptance on component base
    };

    /**
     * @brief Model data for MOTORCMP: parameters, ports, and monitored variables.
     *
     * @tparam real_type Real parameter value type.
     * @tparam index_type Integer index type.
     *
     * @see Motorcmp
     */
    template <typename real_type, typename index_type>
    using MotorcmpData =
        ComponentData<real_type,
                      index_type,
                      MotorcmpParameters,
                      MotorcmpBuses,
                      MotorcmpSignalInputs,
                      MotorcmpSignalOutputs,
                      MotorcmpMonitorableVariables,
                      MotorcmpInitialValues>;

    /// Type of the manifest of the MOTORCMP data
    using MotorcmpManifest = ComponentManifest<MotorcmpParameters,
                                               MotorcmpBuses,
                                               MotorcmpSignalInputs,
                                               MotorcmpSignalOutputs,
                                               MotorcmpMonitorableVariables,
                                               MotorcmpInitialValues>;

    /// Units, symbols and descriptions of the MOTORCMP data
    inline constexpr MotorcmpManifest MOTORCMP_MANIFEST{
        .class_name     = "Motorcmp",
        .description    = "Induction motor load model of the composite load models",
        .parameters     = {{
            {MotorcmpParameters::Lfm, "-", "L_\\mathrm{fm}", "Ratio of initial active power to motor power base"},
            {MotorcmpParameters::Ra, "p.u.", "R_\\mathrm{a}", "Stator resistance"},
            {MotorcmpParameters::Ls, "p.u.", "L_s", "Synchronous reactance"},
            {MotorcmpParameters::Lp, "p.u.", "L'", "Transient reactance"},
            {MotorcmpParameters::Lpp, "p.u.", "L''", "Sub-transient reactance"},
            {MotorcmpParameters::Tpo, "s", "T'_\\mathrm{po}", "Transient rotor time constant"},
            {MotorcmpParameters::Tppo, "s", "T''_\\mathrm{po}", "Sub-transient rotor time constant"},
            {MotorcmpParameters::H, "s", "H", "Inertia constant"},
            {MotorcmpParameters::Etrq, "-", "E_\\mathrm{trq}", "Load torque speed exponent"},
            {MotorcmpParameters::Ftr1, "-", "F_\\mathrm{tr1}", "Fraction of the motor tripped by the first undervoltage stage"},
            {MotorcmpParameters::Ftr2, "-", "F_\\mathrm{tr2}", "Fraction of the motor tripped by the second undervoltage stage"},
        }},
        .buses          = {{
            {MotorcmpBuses::bus, "Terminal bus"},
        }},
        .inputs         = {},
        .outputs        = {},
        .monitors       = {{
            {MotorcmpMonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
            {MotorcmpMonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
            {MotorcmpMonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
            {MotorcmpMonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
            {MotorcmpMonitorableVariables::omega, "p.u.", "Speed deviation"},
        }},
        .initial_values = {{
            {MotorcmpInitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
            {MotorcmpInitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
            {MotorcmpInitialValues::in_service, "boolean", "Initial service status"},
            {MotorcmpInitialValues::speed, "p.u.", "Speed deviation"},
            {MotorcmpInitialValues::bsh, "p.u.", "Shunt susceptance on component base"},
        }},
    };

    static_assert(MOTORCMP_MANIFEST.complete());
  } // namespace PhasorDynamics
} // namespace GridKit
