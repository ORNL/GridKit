/**
 * @file LdfrData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the LDFR load model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Parameter keys for the LDFR load model.
    enum class LdfrParameters : size_t
    {
      Ple,    ///< \f$m\f$ Constant-power active-power frequency exponent
      Qle,    ///< \f$n\f$ Constant-power reactive-power frequency exponent
      Iple,   ///< \f$r\f$ Constant-current active-current frequency exponent
      Iqle,   ///< \f$s\f$ Constant-current reactive-current frequency exponent
      alphaI, ///< \f$\alpha_I\f$ Constant-current load fraction
    };

    /// Buses for the LDFR load model.
    enum class LdfrBuses : size_t
    {
      bus, ///< Terminal bus ID
    };

    /// Signal inputs for the LDFR load model.
    enum class LdfrSignalInputs : size_t
    {
      freq, ///< Optional bus frequency, absolute per unit signal ID
    };

    /// Signal outputs for the LDFR load model.
    enum class LdfrSignalOutputs : size_t
    {
    };

    /// Variables available through the monitor interface.
    enum class LdfrMonitorableVariables : size_t
    {
      ir, ///< Terminal current, real component (system base)
      ii, ///< Terminal current, imaginary component (system base)
      p,  ///< Active power into the bus (system base)
      q,  ///< Reactive power into the bus (system base)
    };

    /// Initial values for the LDFR load model.
    enum class LdfrInitialValues : size_t
    {
      ir,         ///< Initial real terminal current into the bus on system base
      ii,         ///< Initial imaginary terminal current into the bus on system base
      in_service, ///< Initial service status
      freq,       ///< Bus frequency, absolute per unit
    };

    /**
     * @brief Model data for LDFR: parameters, ports, and monitored variables.
     *
     * @tparam real_type Real parameter value type.
     * @tparam index_type Integer index type.
     *
     * @see Ldfr
     */
    template <typename real_type, typename index_type>
    using LdfrData =
        ComponentData<real_type,
                      index_type,
                      LdfrParameters,
                      LdfrBuses,
                      LdfrSignalInputs,
                      LdfrSignalOutputs,
                      LdfrMonitorableVariables,
                      LdfrInitialValues>;

    /// Type of the manifest of the LDFR data
    using LdfrManifest = ComponentManifest<LdfrParameters,
                                           LdfrBuses,
                                           LdfrSignalInputs,
                                           LdfrSignalOutputs,
                                           LdfrMonitorableVariables,
                                           LdfrInitialValues>;

    /// Units, symbols and descriptions of the LDFR data
    inline constexpr LdfrManifest LDFR_MANIFEST{
        .class_name     = "Ldfr",
        .description    = "Constant-power and constant-current load model with frequency exponents",
        .parameters     = {{
            {LdfrParameters::Ple, "-", "m", "Constant-power active-power frequency exponent"},
            {LdfrParameters::Qle, "-", "n", "Constant-power reactive-power frequency exponent"},
            {LdfrParameters::Iple, "-", "r", "Constant-current active-current frequency exponent"},
            {LdfrParameters::Iqle, "-", "s", "Constant-current reactive-current frequency exponent"},
            {LdfrParameters::alphaI, "-", "\\alpha_I", "Constant-current load fraction"},
        }},
        .buses          = {{
            {LdfrBuses::bus, "Terminal bus"},
        }},
        .inputs         = {{
            {LdfrSignalInputs::freq, "Bus frequency, absolute per unit"},
        }},
        .outputs        = {},
        .monitors       = {{
            {LdfrMonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
            {LdfrMonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
            {LdfrMonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
            {LdfrMonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
        }},
        .initial_values = {{
            {LdfrInitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
            {LdfrInitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
            {LdfrInitialValues::in_service, "boolean", "Initial service status"},
            {LdfrInitialValues::freq, "p.u.", "Bus frequency, absolute per unit"},
        }},
    };

    static_assert(LDFR_MANIFEST.complete());
  } // namespace PhasorDynamics
} // namespace GridKit
