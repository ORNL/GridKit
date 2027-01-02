/**
 * @file BusData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for EMT buses.
 */

#pragma once

#include <cstddef>

#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Parameters of a `Bus`
    enum class BusParameters : size_t
    {
      num_phases,      ///< Number of phases
      base_voltage_kv, ///< Base voltage [kV]
    };

    /// Monitorable variables of a `Bus`
    enum class BusMonitorableVariables : size_t
    {
      v, ///< Bus voltage [V]
    };

    /// Initial values of a `Bus`
    enum class BusInitialValues : size_t
    {
      v, ///< Bus voltage
    };

    /// Contains modeling data for a `Bus`
    template <typename real_type, typename index_type>
    struct BusData : public ComponentData<real_type,
                                          index_type,
                                          BusParameters,
                                          Utilities::EmptyEnum,
                                          Utilities::EmptyEnum,
                                          Utilities::EmptyEnum,
                                          BusMonitorableVariables,
                                          BusInitialValues>
    {
      index_type bus_id{0}; ///< The unique ID of the bus
    };

    /// Type of the manifest of a `Bus`
    using BusManifest = ComponentManifest<BusParameters,
                                          Utilities::EmptyEnum,
                                          Utilities::EmptyEnum,
                                          Utilities::EmptyEnum,
                                          BusMonitorableVariables,
                                          BusInitialValues>;

    /// Units, symbols and descriptions of a `Bus`
    inline constexpr BusManifest BUS_MANIFEST{
        .class_name     = "Bus",
        .description    = "Polyphase bus",
        .parameters     = {{
            {BusParameters::num_phases, "-", "N", "Number of phases"},
            {BusParameters::base_voltage_kv, "kV", "V^\\mathrm{base}", "Base voltage"},
        }},
        .buses          = {},
        .inputs         = {},
        .outputs        = {},
        .monitors       = {{
            {BusMonitorableVariables::v, "V", "Bus voltage"},
        }},
        .initial_values = {{
            {BusInitialValues::v, "V", "Bus voltage"},
        }},
    };

    static_assert(BUS_MANIFEST.complete());
  } // namespace EMT
} // namespace GridKit
