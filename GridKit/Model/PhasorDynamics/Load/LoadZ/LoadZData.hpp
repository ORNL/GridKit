/**
 * @file LoadZData.hpp
 * @author Slaven Peles (peless@ornl.gov)
 * @brief Modeling data for loads
 *
 */
#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Initial parameters for a load
    enum class LoadZParameters : size_t
    {
      R, ///< Load resistance
      X, ///< Load reactance
    };

    /// Buses for a load
    enum class LoadZBuses : size_t
    {
      bus, ///< Unique ID of the bus to which the load is connected
    };

    /// Signal inputs supported for a load
    enum class LoadZSignalInputs : size_t
    {
      shed, ///< Fraction of the load disconnected
    };

    /// Signal outputs supported for a load
    enum class LoadZSignalOutputs : size_t
    {
    };

    /// Variables able to be monitored for a load
    enum class LoadZMonitorableVariables : size_t
    {
      p,
      q,
    };

    /// Initial values supported for a load
    enum class LoadZInitialValues : size_t
    {
      ir,         ///< Initial real terminal current into the bus on system base
      ii,         ///< Initial imaginary terminal current into the bus on system base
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
    using LoadZData =
        ComponentData<real_type,
                      index_type,
                      LoadZParameters,
                      LoadZBuses,
                      LoadZSignalInputs,
                      LoadZSignalOutputs,
                      LoadZMonitorableVariables,
                      LoadZInitialValues>;

    /// Type of the manifest of the LoadZ data
    using LoadZManifest = ComponentManifest<LoadZParameters,
                                            LoadZBuses,
                                            LoadZSignalInputs,
                                            LoadZSignalOutputs,
                                            LoadZMonitorableVariables,
                                            LoadZInitialValues>;

    /// Units, symbols and descriptions of the LoadZ data
    inline constexpr LoadZManifest LOADZ_MANIFEST{
        .class_name     = "LoadZ",
        .description    = "Static constant-impedance load model",
        .parameters     = {{
            {LoadZParameters::R, "p.u.", "R", "Load resistance"},
            {LoadZParameters::X, "p.u.", "X", "Load reactance"},
        }},
        .buses          = {{
            {LoadZBuses::bus, "Terminal bus"},
        }},
        .inputs         = {{
            {LoadZSignalInputs::shed, "Fraction of the load disconnected"},
        }},
        .outputs        = {},
        .monitors       = {{
            {LoadZMonitorableVariables::p, "p.u.", "Active power injected into the connected bus"},
            {LoadZMonitorableVariables::q, "p.u.", "Reactive power injected into the connected bus"},
        }},
        .initial_values = {{
            {LoadZInitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
            {LoadZInitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
            {LoadZInitialValues::in_service, "binary", "Initial service status, defaults to true"},
            {LoadZInitialValues::shed, "-", "Fraction of the load disconnected, defaults to zero"},
        }},
    };

    static_assert(LOADZ_MANIFEST.complete());
  } // namespace PhasorDynamics
} // namespace GridKit
