/**
 * @file MotorxData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the MOTORX load model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Parameter keys for the MOTORX load model.
    enum class MotorxParameters : size_t
    {
      MBase, ///< \f$S^\mathrm{base}\f$ Motor power base
      Rs,    ///< \f$R_\mathrm{s}\f$ Stator resistance
      Xs,    ///< \f$X_\mathrm{s}\f$ Stator leakage reactance
      Xm,    ///< \f$X_\mathrm{m}\f$ Magnetizing reactance
      R1,    ///< \f$R_1\f$ First cage resistance
      X1,    ///< \f$X_1\f$ First cage reactance
      R2,    ///< \f$R_2\f$ Second cage resistance
      X2,    ///< \f$X_2\f$ Second cage reactance
      H,     ///< \f$H\f$ Inertia constant
      D,     ///< \f$D\f$ Mechanical power speed exponent
      pfact, ///< \f$P_\mathrm{fact}\f$ Ratio of motor power base to initial active power
    };

    /// Buses for the MOTORX load model.
    enum class MotorxBuses : size_t
    {
      bus, ///< Terminal bus ID
    };

    /// Signal inputs for the MOTORX load model.
    enum class MotorxSignalInputs : size_t
    {
    };

    /// Signal outputs for the MOTORX load model.
    enum class MotorxSignalOutputs : size_t
    {
    };

    /// Variables available through the monitor interface.
    enum class MotorxMonitorableVariables : size_t
    {
      ir,    ///< Terminal current, real component (system base)
      ii,    ///< Terminal current, imaginary component (system base)
      p,     ///< Active power into the bus (system base)
      q,     ///< Reactive power into the bus (system base)
      omega, ///< Speed deviation
    };

    /// Initial values for the MOTORX load model.
    enum class MotorxInitialValues : size_t
    {
      ir,         ///< Initial real terminal current into the bus on system base
      ii,         ///< Initial imaginary terminal current into the bus on system base
      in_service, ///< Initial service status
      speed,      ///< Speed deviation
      bsh,        ///< Shunt susceptance on component base
    };

    /**
     * @brief Model data for MOTORX: parameters, ports, and monitored variables.
     *
     * @tparam real_type Real parameter value type.
     * @tparam index_type Integer index type.
     *
     * @see Motorx
     */
    template <typename real_type, typename index_type>
    using MotorxData =
        ComponentData<real_type,
                      index_type,
                      MotorxParameters,
                      MotorxBuses,
                      MotorxSignalInputs,
                      MotorxSignalOutputs,
                      MotorxMonitorableVariables,
                      MotorxInitialValues>;

    /// Type of the manifest of the MOTORX data
    using MotorxManifest = ComponentManifest<MotorxParameters,
                                             MotorxBuses,
                                             MotorxSignalInputs,
                                             MotorxSignalOutputs,
                                             MotorxMonitorableVariables,
                                             MotorxInitialValues>;

    /// Units, symbols and descriptions of the MOTORX data
    inline constexpr MotorxManifest MOTORX_MANIFEST{
        .class_name     = "Motorx",
        .description    = "Single- or double-cage induction motor load model with circuit parameters",
        .parameters     = {{
            {MotorxParameters::MBase, "MVA", "S^\\mathrm{base}", "Motor power base"},
            {MotorxParameters::Rs, "p.u.", "R_\\mathrm{s}", "Stator resistance"},
            {MotorxParameters::Xs, "p.u.", "X_\\mathrm{s}", "Stator leakage reactance"},
            {MotorxParameters::Xm, "p.u.", "X_\\mathrm{m}", "Magnetizing reactance"},
            {MotorxParameters::R1, "p.u.", "R_1", "First cage resistance"},
            {MotorxParameters::X1, "p.u.", "X_1", "First cage reactance"},
            {MotorxParameters::R2, "p.u.", "R_2", "Second cage resistance"},
            {MotorxParameters::X2, "p.u.", "X_2", "Second cage reactance"},
            {MotorxParameters::H, "s", "H", "Inertia constant"},
            {MotorxParameters::D, "-", "D", "Mechanical power speed exponent"},
            {MotorxParameters::pfact, "-", "P_\\mathrm{fact}", "Ratio of motor power base to initial active power"},
        }},
        .buses          = {{
            {MotorxBuses::bus, "Terminal bus"},
        }},
        .inputs         = {},
        .outputs        = {},
        .monitors       = {{
            {MotorxMonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
            {MotorxMonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
            {MotorxMonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
            {MotorxMonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
            {MotorxMonitorableVariables::omega, "p.u.", "Speed deviation"},
        }},
        .initial_values = {{
            {MotorxInitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
            {MotorxInitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
            {MotorxInitialValues::in_service, "boolean", "Initial service status"},
            {MotorxInitialValues::speed, "p.u.", "Speed deviation"},
            {MotorxInitialValues::bsh, "p.u.", "Shunt susceptance on component base"},
        }},
    };

    static_assert(MOTORX_MANIFEST.complete());
  } // namespace PhasorDynamics
} // namespace GridKit
