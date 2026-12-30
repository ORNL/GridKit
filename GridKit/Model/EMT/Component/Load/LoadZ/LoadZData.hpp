/**
 * @file LoadZData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for EMT impedance loads.
 */

#pragma once

#include <cstddef>

#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Parameters of a `LoadZ`
    enum class LoadZParameters : size_t
    {
      num_phases, ///< Number of phases
      Z,          ///< Impedance matrix with one row and column per phase
    };

    /// Buses of a `LoadZ`
    enum class LoadZBuses : size_t
    {
      bus, ///< Bus of the load
    };

    /// Signal inputs of a `LoadZ`
    enum class LoadZSignalInputs : size_t
    {
    };

    /// Signal outputs of a `LoadZ`
    enum class LoadZSignalOutputs : size_t
    {
      i, ///< Current injected into each phase [A]
    };

    /// Monitorable variables of a `LoadZ`
    enum class LoadZMonitorableVariables : size_t
    {
      i, ///< Current injection into the bus [A]
    };

    /// Initial values of a `LoadZ`
    enum class LoadZInitialValues : size_t
    {
      i, ///< Current injection into the bus
      q, ///< Current integral per zero pole at DC
    };

    /// Contains modeling data for a `LoadZ`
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

    /// Type of the manifest of a `LoadZ`
    using LoadZManifest = ComponentManifest<LoadZParameters,
                                            LoadZBuses,
                                            LoadZSignalInputs,
                                            LoadZSignalOutputs,
                                            LoadZMonitorableVariables,
                                            LoadZInitialValues>;

    /// Units, symbols and descriptions of a `LoadZ`
    inline constexpr LoadZManifest LOADZ_MANIFEST{
        .class_name     = "LoadZ",
        .description    = "Polyphase impedance load",
        .parameters     = {{
            {LoadZParameters::num_phases, "-", "N", "Number of phases"},
            {LoadZParameters::Z, "\\Omega", "\\mathbf{z}", "Impedance matrix with one row and column per phase"},
        }},
        .buses          = {{
            {LoadZBuses::bus, "Bus of the load"},
        }},
        .inputs         = {},
        .outputs        = {{
            {LoadZSignalOutputs::i, "Current injection into the bus"},
        }},
        .monitors       = {{
            {LoadZMonitorableVariables::i, "A", "Current injection into the bus"},
        }},
        .initial_values = {{
            {LoadZInitialValues::i, "A", "Current injection into the bus"},
            {LoadZInitialValues::q, "C", "Current integral per zero pole at DC", false},
        }},
    };

    static_assert(LOADZ_MANIFEST.complete() && LOADZ_MANIFEST.signalsComplete());
  } // namespace EMT
} // namespace GridKit
