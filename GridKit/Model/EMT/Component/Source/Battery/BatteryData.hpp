/**
 * @file BatteryData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for EMT batteries.
 */

#pragma once

#include <cstddef>
#include <tuple>

#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Buses of a `Battery`
    enum class BatteryBuses : size_t
    {
      vpos, ///< Positive terminal
      vneg, ///< Negative terminal
    };

    /// Parameters of a `Battery`
    enum class BatteryParameters : size_t
    {
      E, ///< Open-circuit voltage [V]
      R, ///< Internal resistance [ohm]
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

    /// Data of a `Battery`
    template <typename RealT, typename IdxT>
    struct BatteryData
    {
      using Parameters    = BatteryParameters;
      using InitialValues = BatteryInitialValues;

      RealT E{ZERO<RealT>};
      RealT R{ZERO<RealT>};

      std::map<InitialValues, InitialValue<RealT>> initial_values;

      void validateInitialValues(const decltype(initial_values)& values) const
      {
        requireInitialScalars(values);
      }

      static constexpr std::tuple PARAMETERS{Parameter{Parameters::E, &BatteryData::E},
                                             Parameter{Parameters::R, &BatteryData::R}};
    };

    /// Type of the manifest of a `Battery`
    using BatteryManifest = ComponentManifest<BatteryParameters, BatteryBuses, Utilities::EmptyEnum, Utilities::EmptyEnum, BatteryMonitorableVariables, BatteryInitialValues>;

    /// Units, symbols and descriptions of a `Battery`
    inline constexpr BatteryManifest BATTERY_MANIFEST{
        .class_name     = "Battery",
        .description    = "Battery with a constant open-circuit voltage",
        .parameters     = {{
            {BatteryParameters::E, "V", "E", "Open-circuit voltage"},
            {BatteryParameters::R, "ohm", "R", "Internal resistance"},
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
