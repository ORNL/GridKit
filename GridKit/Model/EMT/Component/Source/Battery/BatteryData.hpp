/**
 * @file BatteryData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for EMT batteries.
 */

#pragma once

#include <cstddef>

#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Parameters of a `Battery`
    enum class BatteryParameters : size_t
    {
      E, ///< Open-circuit voltage [V]
      R, ///< Internal resistance [ohm]
    };

    /// Buses of a `Battery`
    enum class BatteryBuses : size_t
    {
      vpos, ///< Positive terminal
      vneg, ///< Negative terminal
    };

    /// Signal inputs of a `Battery`
    enum class BatterySignalInputs : size_t
    {
    };

    /// Signal outputs of a `Battery`
    enum class BatterySignalOutputs : size_t
    {
    };

    /// Monitorable variables of a `Battery`
    enum class BatteryMonitorableVariables : size_t
    {
      i, ///< Current out of the positive terminal [A]
    };

    /// Initial values of a `Battery`
    enum class BatteryInitialValues : size_t
    {
      i, ///< Current out of the positive terminal
    };

    /// Contains modeling data for a `Battery`
    template <typename real_type, typename index_type>
    using BatteryData =
        ComponentData<real_type,
                      index_type,
                      BatteryParameters,
                      BatteryBuses,
                      BatterySignalInputs,
                      BatterySignalOutputs,
                      BatteryMonitorableVariables,
                      BatteryInitialValues>;

    /// Type of the manifest of a `Battery`
    using BatteryManifest = ComponentManifest<BatteryParameters,
                                              BatteryBuses,
                                              BatterySignalInputs,
                                              BatterySignalOutputs,
                                              BatteryMonitorableVariables,
                                              BatteryInitialValues>;

    /// Units, symbols and descriptions of a `Battery`
    inline constexpr BatteryManifest BATTERY_MANIFEST{
        .class_name     = "Battery",
        .description    = "Battery with a constant open-circuit voltage",
        .parameters     = {{
            {BatteryParameters::E, "V", "E", "Open-circuit voltage"},
            {BatteryParameters::R, "\\Omega", "R", "Internal resistance"},
        }},
        .buses          = {{
            {BatteryBuses::vpos, "Positive terminal"},
            {BatteryBuses::vneg, "Negative terminal"},
        }},
        .inputs         = {},
        .outputs        = {},
        .monitors       = {{
            {BatteryMonitorableVariables::i, "A", "Current out of the positive terminal"},
        }},
        .initial_values = {{
            {BatteryInitialValues::i, "A", "Current out of the positive terminal"},
        }},
    };

    static_assert(BATTERY_MANIFEST.complete());
  } // namespace EMT
} // namespace GridKit
