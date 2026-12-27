/**
 * @file LoadRLCData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for EMT parallel RLC loads.
 */

#pragma once

#include <cstddef>

#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Parameters of a `LoadRLC`
    enum class LoadRLCParameters : size_t
    {
      num_phases, ///< Number of phases
      R,          ///< Resistance of each phase [ohm]
      L,          ///< Inductance of each phase [H]
      C,          ///< Capacitance of each phase [F]
    };

    /// Buses of a `LoadRLC`
    enum class LoadRLCBuses : size_t
    {
      bus, ///< Bus of the load
    };

    /// Signal inputs of a `LoadRLC`
    enum class LoadRLCSignalInputs : size_t
    {
    };

    /// Signal outputs of a `LoadRLC`
    enum class LoadRLCSignalOutputs : size_t
    {
    };

    /// Monitorable variables of a `LoadRLC`
    enum class LoadRLCMonitorableVariables : size_t
    {
      i_l, ///< Inductor current of each phase into the bus [A]
      i,   ///< Current injection into the bus [A]
    };

    /// Initial values of a `LoadRLC`
    enum class LoadRLCInitialValues : size_t
    {
      i, ///< Current injection into the bus
    };

    /// Contains modeling data for a `LoadRLC`
    template <typename real_type, typename index_type>
    using LoadRLCData =
        ComponentData<real_type,
                      index_type,
                      LoadRLCParameters,
                      LoadRLCBuses,
                      LoadRLCSignalInputs,
                      LoadRLCSignalOutputs,
                      LoadRLCMonitorableVariables,
                      LoadRLCInitialValues>;

    /// Type of the manifest of a `LoadRLC`
    using LoadRLCManifest = ComponentManifest<LoadRLCParameters,
                                              LoadRLCBuses,
                                              LoadRLCSignalInputs,
                                              LoadRLCSignalOutputs,
                                              LoadRLCMonitorableVariables,
                                              LoadRLCInitialValues>;

    /// Units, symbols and descriptions of a `LoadRLC`
    inline constexpr LoadRLCManifest LOADRLC_MANIFEST{
        .class_name     = "LoadRLC",
        .description    = "Polyphase load with a resistor, an inductor and a capacitor in parallel",
        .parameters     = {{
            {LoadRLCParameters::num_phases, "-", "N", "Number of phases"},
            {LoadRLCParameters::R, "\\Omega", "\\mathbf{R}", "Resistance of each phase"},
            {LoadRLCParameters::L, "H", "\\mathbf{L}", "Inductance of each phase"},
            {LoadRLCParameters::C, "F", "\\mathbf{C}", "Capacitance of each phase"},
        }},
        .buses          = {{
            {LoadRLCBuses::bus, "Bus of the load"},
        }},
        .inputs         = {},
        .outputs        = {},
        .monitors       = {{
            {LoadRLCMonitorableVariables::i_l, "A", "Inductor current of each phase into the bus"},
            {LoadRLCMonitorableVariables::i, "A", "Current injection into the bus"},
        }},
        .initial_values = {{
            {LoadRLCInitialValues::i, "A", "Current injection into the bus"},
        }},
    };

    static_assert(LOADRLC_MANIFEST.complete() && LOADRLC_MANIFEST.signalsComplete());
  } // namespace EMT
} // namespace GridKit
