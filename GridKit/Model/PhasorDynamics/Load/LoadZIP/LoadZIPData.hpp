
#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Parameters for a loadZIP
    enum class LoadZIPParameters : size_t
    {
      alphaI, ///< Fraction of load represented as constant current
      alphaP, ///< Fraction of load represented as constant power
    };

    /// Buses for a loadZIP
    enum class LoadZIPBuses : size_t
    {
      bus, ///< Unique ID of the bus to which the loadZIP is connected
    };

    /// Signal inputs supported for a loadZIP
    enum class LoadZIPSignalInputs : size_t
    {
      shed, ///< Fraction of the load disconnected
    };

    /// Signal outputs supported for a loadZIP
    enum class LoadZIPSignalOutputs : size_t
    {
    };

    /// Variables able to be monitored for a loadZIP
    enum class LoadZIPMonitorableVariables : size_t
    {
      ir,
      ii,
      im,
      p,
      q,
    };

    /// Initial values supported for a loadZIP
    enum class LoadZIPInitialValues : size_t
    {
      ir,         ///< Initial real terminal current into the bus on system base; defaults to zero
      ii,         ///< Initial imaginary terminal current into the bus on system base; defaults to zero
      in_service, ///< Initial service status; defaults to true
      shed,       ///< Fraction of the load disconnected; defaults to zero
    };

    /**
     * @brief Contains modeling data for a load
     *
     * @tparam real_type  Real parameter data type
     * @tparam index_type Integer parameter data type
     *
     * Integer parameters are of the same type as matrix and vector indices.
     */
    template <typename real_type, typename index_type>
    using LoadZIPData =
        ComponentData<real_type,
                      index_type,
                      LoadZIPParameters,
                      LoadZIPBuses,
                      LoadZIPSignalInputs,
                      LoadZIPSignalOutputs,
                      LoadZIPMonitorableVariables,
                      LoadZIPInitialValues>;

    /// Type of the manifest of the LoadZIP data
    using LoadZIPManifest = ComponentManifest<LoadZIPParameters,
                                              LoadZIPBuses,
                                              LoadZIPSignalInputs,
                                              LoadZIPSignalOutputs,
                                              LoadZIPMonitorableVariables,
                                              LoadZIPInitialValues>;

    /// Units, symbols and descriptions of the LoadZIP data
    inline constexpr LoadZIPManifest LOADZIP_MANIFEST{
        .class_name     = "LoadZIP",
        .description    = "Static constant-impedance, constant-current, and constant-power load model",
        .parameters     = {{
            {LoadZIPParameters::alphaI, "-", "\\alpha_I", "Constant current load fraction"},
            {LoadZIPParameters::alphaP, "-", "\\alpha_P", "Constant power load fraction"},
        }},
        .buses          = {{
            {LoadZIPBuses::bus, "Terminal bus"},
        }},
        .inputs         = {{
            {LoadZIPSignalInputs::shed, "Fraction of the load disconnected"},
        }},
        .outputs        = {},
        .monitors       = {{
            {LoadZIPMonitorableVariables::ir, "p.u.", "Terminal current, real component"},
            {LoadZIPMonitorableVariables::ii, "p.u.", "Terminal current, imaginary component"},
            {LoadZIPMonitorableVariables::im, "p.u.", "Terminal current magnitude"},
            {LoadZIPMonitorableVariables::p, "p.u.", "Active power injected into the connected bus"},
            {LoadZIPMonitorableVariables::q, "p.u.", "Reactive power injected into the connected bus"},
        }},
        .initial_values = {{
            {LoadZIPInitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base, defaults to zero"},
            {LoadZIPInitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base, defaults to zero"},
            {LoadZIPInitialValues::in_service, "binary", "Initial service status, defaults to true"},
            {LoadZIPInitialValues::shed, "-", "Fraction of the load disconnected, defaults to zero"},
        }},
    };

    static_assert(LOADZIP_MANIFEST.complete());
  } // namespace PhasorDynamics
} // namespace GridKit
