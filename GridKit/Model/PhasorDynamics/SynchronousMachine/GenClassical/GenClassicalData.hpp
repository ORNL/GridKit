/**
 * @file GenClassicalData.hpp
 * @author Slaven Peles (peless@ornl.gov)
 * @brief Modeling data for a classical generator model.
 *
 */
#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Initial parameters for a classical generator model
    enum class GenClassicalParameters : size_t
    {
      H,   ///< \f$H\f$ Rotor inertia
      D,   ///< \f$D\f$ Damping coefficient
      Ra,  ///< \f$R_a\f$ Armature resistance
      Xdp, ///< \f$X'_d\f$ Direct-axis transient reactance
      mva, ///< \f$S^\mathrm{base}\f$ Component power base
    };

    /// Buses for a classical generator model
    enum class GenClassicalBuses : size_t
    {
      bus, ///< Unique ID of the connecting bus
    };

    /// Signal inputs for a classical generator model
    enum class GenClassicalSignalInputs : size_t
    {
      pmech, ///< \f$P_m\f$ Unique ID of the signal providing mechanical power
      efd,   ///< \f$E_{fd}\f$ Unique ID of the signal providing exciter field voltage
    };

    /// Signal outputs for a classical generator model
    enum class GenClassicalSignalOutputs : size_t
    {
      speed, ///< \f$\omega\f$ Unique ID of the signal receiving speed deviation
      pelec, ///< Unique ID of the signal receiving electrical power
      ir,    ///< Unique ID of the signal receiving the real terminal current
      ii,    ///< Unique ID of the signal receiving the imaginary terminal current
    };

    /// Variables able to be monitored for a classical generator model
    enum class GenClassicalMonitorableVariables : size_t
    {
      ir,    ///< \f$I_r\f$ Network-frame real terminal current
      ii,    ///< \f$I_i\f$ Network-frame imaginary terminal current
      p,     ///< \f$P\f$ Active power
      q,     ///< \f$Q\f$ Reactive power
      delta, ///< \f$\delta\f$ Rotor angle
      omega, ///< \f$\omega\f$ Speed deviation
      speed, ///< \f$1+\omega\f$ Per-unit machine speed
    };

    /// Initial values for a classical generator model
    enum class GenClassicalInitialValues : size_t
    {
      ir,         ///< \f$I_r\f$ Initial real terminal current into the bus on system base; defaults to zero
      ii,         ///< \f$I_i\f$ Initial imaginary terminal current into the bus on system base; defaults to zero
      in_service, ///< Initial service status; defaults to true
      pmech,      ///< \f$P_m\f$ Mechanical power on system base
      efd,        ///< \f$E_{fd}\f$ Internal transient EMF
      speed,      ///< \f$\omega\f$ Machine speed deviation
      pelec,      ///< Electrical power output
    };

    /**
     * @brief Contains modeling data for a classical generator model.
     *
     * @tparam real_type  Real parameter data type
     * @tparam index_type Integer parameter data type
     *
     * Integer parameters are of the same type as matrix and vector indices.
     */
    template <typename real_type, typename index_type>
    using GenClassicalData =
        ComponentData<real_type,
                      index_type,
                      GenClassicalParameters,
                      GenClassicalBuses,
                      GenClassicalSignalInputs,
                      GenClassicalSignalOutputs,
                      GenClassicalMonitorableVariables,
                      GenClassicalInitialValues>;

    /// Type of the manifest of the GenClassical data
    using GenClassicalManifest = ComponentManifest<GenClassicalParameters,
                                                   GenClassicalBuses,
                                                   GenClassicalSignalInputs,
                                                   GenClassicalSignalOutputs,
                                                   GenClassicalMonitorableVariables,
                                                   GenClassicalInitialValues>;

    /// Units, symbols and descriptions of the GenClassical data
    inline constexpr GenClassicalManifest GENCLASSICAL_MANIFEST{
        .class_name     = "GenClassical",
        .description    = "Second-order classical synchronous machine model",
        .parameters     = {{
            {GenClassicalParameters::H, "s", "H", "Rotor inertia"},
            {GenClassicalParameters::D, "p.u.", "D", "Damping coefficient"},
            {GenClassicalParameters::Ra, "p.u.", "R_\\mathrm{a}", "Armature resistance"},
            {GenClassicalParameters::Xdp, "p.u.", "X'_d", "Direct-axis transient reactance"},
            {GenClassicalParameters::mva, "MVA", "S^\\mathrm{base}", "GENCLS component power base"},
        }},
        .buses          = {{
            {GenClassicalBuses::bus, "Terminal bus voltage"},
        }},
        .inputs         = {{
            {GenClassicalSignalInputs::pmech, "Mechanical-power input, system base"},
            {GenClassicalSignalInputs::efd, "Internal transient EMF input on machine base"},
        }},
        .outputs        = {{
            {GenClassicalSignalOutputs::speed, "Speed-deviation output"},
            {GenClassicalSignalOutputs::pelec, "Electrical power output, system base"},
            {GenClassicalSignalOutputs::ir, "Terminal-current real component, system base"},
            {GenClassicalSignalOutputs::ii, "Terminal-current imaginary component, system base"},
        }},
        .monitors       = {{
            {GenClassicalMonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
            {GenClassicalMonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
            {GenClassicalMonitorableVariables::p, "p.u.", "Active power, system base"},
            {GenClassicalMonitorableVariables::q, "p.u.", "Reactive power, system base"},
            {GenClassicalMonitorableVariables::delta, "rad", "Machine internal rotor angle"},
            {GenClassicalMonitorableVariables::omega, "p.u.", "Machine speed deviation"},
            {GenClassicalMonitorableVariables::speed, "p.u.", "Per-unit machine speed"},
        }},
        .initial_values = {{
            {GenClassicalInitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base, defaults to zero"},
            {GenClassicalInitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base, defaults to zero"},
            {GenClassicalInitialValues::in_service, "binary", "Initial service status, defaults to true"},
            {GenClassicalInitialValues::pmech, "p.u.", "Mechanical power on system base"},
            {GenClassicalInitialValues::efd, "p.u.", "Internal transient EMF"},
            {GenClassicalInitialValues::speed, "p.u.", "Machine speed deviation"},
            {GenClassicalInitialValues::pelec, "p.u.", "Electrical power output, system base"},
        }},
    };

    static_assert(GENCLASSICAL_MANIFEST.complete());
  } // namespace PhasorDynamics
} // namespace GridKit
