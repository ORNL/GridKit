/**
 * @file SwitchData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for EMT switches.
 */

#pragma once

#include <cstddef>

#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Parameters of a `Switch`
    enum class SwitchParameters : size_t
    {
      num_phases, ///< Number of phases
    };

    /// Buses of a `Switch`
    enum class SwitchBuses : size_t
    {
      bus1, ///< Bus at terminal 1
      bus2, ///< Bus at terminal 2
    };

    /// Signal inputs of a `Switch`
    enum class SwitchSignalInputs : size_t
    {
      open, ///< Command by phase, 1 open and 0 closed
    };

    /// Signal outputs of a `Switch`
    enum class SwitchSignalOutputs : size_t
    {
    };

    /// Monitorable variables of a `Switch`
    enum class SwitchMonitorableVariables : size_t
    {
      i12, ///< Series current from terminal 1 to terminal 2 [A]
    };

    /// Initial values of a `Switch`
    enum class SwitchInitialValues : size_t
    {
      i12,  ///< Series current from terminal 1 to terminal 2
      open, ///< Command by phase, 1 open and 0 closed
    };

    /// Contains modeling data for a `Switch`
    template <typename real_type, typename index_type>
    using SwitchData =
        ComponentData<real_type,
                      index_type,
                      SwitchParameters,
                      SwitchBuses,
                      SwitchSignalInputs,
                      SwitchSignalOutputs,
                      SwitchMonitorableVariables,
                      SwitchInitialValues>;

    /// Type of the manifest of a `Switch`
    using SwitchManifest = ComponentManifest<SwitchParameters,
                                             SwitchBuses,
                                             SwitchSignalInputs,
                                             SwitchSignalOutputs,
                                             SwitchMonitorableVariables,
                                             SwitchInitialValues>;

    /// Units, symbols and descriptions of a `Switch`
    inline constexpr SwitchManifest SWITCH_MANIFEST{
        .class_name     = "Switch",
        .description    = "Ideal polyphase switch between two buses",
        .parameters     = {{
            {SwitchParameters::num_phases, "-", "N", "Number of phases"},
        }},
        .buses          = {{
            {SwitchBuses::bus1, "Bus at terminal 1"},
            {SwitchBuses::bus2, "Bus at terminal 2"},
        }},
        .inputs         = {{
            {SwitchSignalInputs::open, "Command by phase, 1 open and 0 closed"},
        }},
        .outputs        = {},
        .monitors       = {{
            {SwitchMonitorableVariables::i12, "A", "Series current from terminal 1 to terminal 2"},
        }},
        .initial_values = {{
            {SwitchInitialValues::i12, "A", "Series current from terminal 1 to terminal 2"},
            {SwitchInitialValues::open, "-", "Command by phase, 1 open and 0 closed"},
        }},
    };

    static_assert(SWITCH_MANIFEST.complete() && SWITCH_MANIFEST.signalsComplete());
  } // namespace EMT
} // namespace GridKit
