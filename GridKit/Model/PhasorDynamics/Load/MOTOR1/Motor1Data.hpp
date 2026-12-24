/**
 * @file Motor1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the MOTOR1 motor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Parameter keys for the MOTOR1 motor model.
    enum class Motor1Parameters : size_t
    {
      mva,  ///< \f$S^\mathrm{base}\f$ Component power base
      Ls,   ///< \f$L_s\f$ Synchronous reactance
      Lp,   ///< \f$L'\f$ Transient reactance
      Ra,   ///< \f$R_a\f$ Stator resistance
      Tpo,  ///< \f$T'_o\f$ Transient rotor time constant
      H,    ///< \f$H\f$ Inertia constant
      D,    ///< \f$D\f$ Load torque speed exponent
      SE1,  ///< \f$S_{E1}\f$ Saturation factor at 1.0 pu flux
      SE2,  ///< \f$S_{E2}\f$ Saturation factor at 1.2 pu flux
      Lpp,  ///< \f$L''\f$ Sub-transient reactance
      Ll,   ///< \f$L_\ell\f$ Stator leakage reactance
      Tppo, ///< \f$T''_o\f$ Sub-transient rotor time constant
    };

    /// Buses for the MOTOR1 motor model.
    enum class Motor1Buses : size_t
    {
      bus, ///< Terminal bus ID
    };

    /// Signal inputs for the MOTOR1 motor model.
    enum class Motor1SignalInputs : size_t
    {
    };

    /// Signal outputs for the MOTOR1 motor model.
    enum class Motor1SignalOutputs : size_t
    {
    };

    /// Variables available through the monitor interface.
    enum class Motor1MonitorableVariables : size_t
    {
      ir,    ///< Terminal current, real component (system base)
      ii,    ///< Terminal current, imaginary component (system base)
      p,     ///< Active power into the bus (system base)
      q,     ///< Reactive power into the bus (system base)
      omega, ///< Speed deviation
    };

    /// Initial values for the MOTOR1 motor model.
    enum class Motor1InitialValues : size_t
    {
      ir,         ///< Initial real terminal current into the bus on system base
      ii,         ///< Initial imaginary terminal current into the bus on system base
      in_service, ///< Initial service status
      speed,      ///< Speed deviation
      bsh,        ///< Shunt susceptance on component base
    };

    /**
     * @brief Model data for MOTOR1: parameters, ports, and monitored variables.
     *
     * @tparam real_type Real parameter value type.
     * @tparam index_type Integer index type.
     *
     * @see Motor1
     */
    template <typename real_type, typename index_type>
    using Motor1Data =
        ComponentData<real_type,
                      index_type,
                      Motor1Parameters,
                      Motor1Buses,
                      Motor1SignalInputs,
                      Motor1SignalOutputs,
                      Motor1MonitorableVariables,
                      Motor1InitialValues>;

    /// Type of the manifest of the MOTOR1 data
    using Motor1Manifest = ComponentManifest<Motor1Parameters,
                                             Motor1Buses,
                                             Motor1SignalInputs,
                                             Motor1SignalOutputs,
                                             Motor1MonitorableVariables,
                                             Motor1InitialValues>;

    /// Units, symbols and descriptions of the MOTOR1 data
    inline constexpr Motor1Manifest MOTOR1_MANIFEST{
        .class_name     = "Motor1",
        .description    = "Squirrel-cage induction motor model with rotor flux dynamics and air-gap saturation",
        .parameters     = {{
            {Motor1Parameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
            {Motor1Parameters::Ls, "p.u.", "L_s", "Synchronous reactance"},
            {Motor1Parameters::Lp, "p.u.", "L'", "Transient reactance"},
            {Motor1Parameters::Ra, "p.u.", "R_a", "Stator resistance"},
            {Motor1Parameters::Tpo, "s", "T'_o", "Transient rotor time constant"},
            {Motor1Parameters::H, "s", "H", "Inertia constant"},
            {Motor1Parameters::D, "-", "D", "Load torque speed exponent"},
            {Motor1Parameters::SE1, "p.u.", "S_{E1}", "Saturation factor at 1.0 pu flux"},
            {Motor1Parameters::SE2, "p.u.", "S_{E2}", "Saturation factor at 1.2 pu flux"},
            {Motor1Parameters::Lpp, "p.u.", "L''", "Sub-transient reactance"},
            {Motor1Parameters::Ll, "p.u.", "L_\\ell", "Stator leakage reactance"},
            {Motor1Parameters::Tppo, "s", "T''_o", "Sub-transient rotor time constant"},
        }},
        .buses          = {{
            {Motor1Buses::bus, "Terminal bus"},
        }},
        .inputs         = {},
        .outputs        = {},
        .monitors       = {{
            {Motor1MonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
            {Motor1MonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
            {Motor1MonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
            {Motor1MonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
            {Motor1MonitorableVariables::omega, "p.u.", "Speed deviation"},
        }},
        .initial_values = {{
            {Motor1InitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
            {Motor1InitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
            {Motor1InitialValues::in_service, "boolean", "Initial service status"},
            {Motor1InitialValues::speed, "p.u.", "Speed deviation"},
            {Motor1InitialValues::bsh, "p.u.", "Shunt susceptance on component base"},
        }},
    };

    static_assert(MOTOR1_MANIFEST.complete());
  } // namespace PhasorDynamics
} // namespace GridKit
