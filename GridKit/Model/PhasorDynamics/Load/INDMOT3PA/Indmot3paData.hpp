/**
 * @file Indmot3paData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the INDMOT3PA load model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Parameter keys for the INDMOT3PA load model.
    enum class Indmot3paParameters : size_t
    {
      Flag, ///< \f$s_\mathrm{f}\f$ Bus frequency flag
      Lfm,  ///< \f$L_\mathrm{fm}\f$ Ratio of initial active power to motor power base
      Rs,   ///< \f$R_\mathrm{s}\f$ Stator resistance
      Xs,   ///< \f$X_\mathrm{s}\f$ Stator leakage reactance
      Xm,   ///< \f$X_\mathrm{m}\f$ Magnetizing reactance
      R1,   ///< \f$R_1\f$ First cage resistance
      X1,   ///< \f$X_1\f$ First cage reactance
      R2,   ///< \f$R_2\f$ Second cage resistance
      X2,   ///< \f$X_2\f$ Second cage reactance
      H,    ///< \f$H\f$ Inertia constant
      Etrq, ///< \f$E_\mathrm{trq}\f$ Load torque speed exponent
      Ftr1, ///< \f$F_\mathrm{tr1}\f$ Fraction of the motor tripped by the first undervoltage stage
      Ftr2, ///< \f$F_\mathrm{tr2}\f$ Fraction of the motor tripped by the second undervoltage stage
    };

    /// Buses for the INDMOT3PA load model.
    enum class Indmot3paBuses : size_t
    {
      bus, ///< Terminal bus ID
    };

    /// Signal inputs for the INDMOT3PA load model.
    enum class Indmot3paSignalInputs : size_t
    {
      freq, ///< Optional bus frequency, absolute per unit signal ID
    };

    /// Signal outputs for the INDMOT3PA load model.
    enum class Indmot3paSignalOutputs : size_t
    {
    };

    /// Variables available through the monitor interface.
    enum class Indmot3paMonitorableVariables : size_t
    {
      ir,    ///< Terminal current, real component (system base)
      ii,    ///< Terminal current, imaginary component (system base)
      p,     ///< Active power into the bus (system base)
      q,     ///< Reactive power into the bus (system base)
      omega, ///< Speed deviation
    };

    /// Initial values for the INDMOT3PA load model.
    enum class Indmot3paInitialValues : size_t
    {
      ir,         ///< Initial real terminal current into the bus on system base
      ii,         ///< Initial imaginary terminal current into the bus on system base
      in_service, ///< Initial service status
      freq,       ///< Bus frequency, absolute per unit
      speed,      ///< Speed deviation
      bsh,        ///< Shunt susceptance on component base
    };

    /**
     * @brief Model data for INDMOT3PA: parameters, ports, and monitored variables.
     *
     * @tparam real_type Real parameter value type.
     * @tparam index_type Integer index type.
     *
     * @see Indmot3pa
     */
    template <typename real_type, typename index_type>
    using Indmot3paData =
        ComponentData<real_type,
                      index_type,
                      Indmot3paParameters,
                      Indmot3paBuses,
                      Indmot3paSignalInputs,
                      Indmot3paSignalOutputs,
                      Indmot3paMonitorableVariables,
                      Indmot3paInitialValues>;

    /// Type of the manifest of the INDMOT3PA data
    using Indmot3paManifest = ComponentManifest<Indmot3paParameters,
                                                Indmot3paBuses,
                                                Indmot3paSignalInputs,
                                                Indmot3paSignalOutputs,
                                                Indmot3paMonitorableVariables,
                                                Indmot3paInitialValues>;

    /// Units, symbols and descriptions of the INDMOT3PA data
    inline constexpr Indmot3paManifest INDMOT3PA_MANIFEST{
        .class_name     = "Indmot3pa",
        .description    = "Three-phase induction motor load model without saturation",
        .parameters     = {{
            {Indmot3paParameters::Flag, "integer", "s_\\mathrm{f}", "Bus frequency flag"},
            {Indmot3paParameters::Lfm, "-", "L_\\mathrm{fm}", "Ratio of initial active power to motor power base"},
            {Indmot3paParameters::Rs, "p.u.", "R_\\mathrm{s}", "Stator resistance"},
            {Indmot3paParameters::Xs, "p.u.", "X_\\mathrm{s}", "Stator leakage reactance"},
            {Indmot3paParameters::Xm, "p.u.", "X_\\mathrm{m}", "Magnetizing reactance"},
            {Indmot3paParameters::R1, "p.u.", "R_1", "First cage resistance"},
            {Indmot3paParameters::X1, "p.u.", "X_1", "First cage reactance"},
            {Indmot3paParameters::R2, "p.u.", "R_2", "Second cage resistance"},
            {Indmot3paParameters::X2, "p.u.", "X_2", "Second cage reactance"},
            {Indmot3paParameters::H, "s", "H", "Inertia constant"},
            {Indmot3paParameters::Etrq, "-", "E_\\mathrm{trq}", "Load torque speed exponent"},
            {Indmot3paParameters::Ftr1, "-", "F_\\mathrm{tr1}", "Fraction of the motor tripped by the first undervoltage stage"},
            {Indmot3paParameters::Ftr2, "-", "F_\\mathrm{tr2}", "Fraction of the motor tripped by the second undervoltage stage"},
        }},
        .buses          = {{
            {Indmot3paBuses::bus, "Terminal bus"},
        }},
        .inputs         = {{
            {Indmot3paSignalInputs::freq, "Bus frequency, absolute per unit"},
        }},
        .outputs        = {},
        .monitors       = {{
            {Indmot3paMonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
            {Indmot3paMonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
            {Indmot3paMonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
            {Indmot3paMonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
            {Indmot3paMonitorableVariables::omega, "p.u.", "Speed deviation"},
        }},
        .initial_values = {{
            {Indmot3paInitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
            {Indmot3paInitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
            {Indmot3paInitialValues::in_service, "boolean", "Initial service status"},
            {Indmot3paInitialValues::freq, "p.u.", "Bus frequency, absolute per unit"},
            {Indmot3paInitialValues::speed, "p.u.", "Speed deviation"},
            {Indmot3paInitialValues::bsh, "p.u.", "Shunt susceptance on component base"},
        }},
    };

    static_assert(INDMOT3PA_MANIFEST.complete());
  } // namespace PhasorDynamics
} // namespace GridKit
