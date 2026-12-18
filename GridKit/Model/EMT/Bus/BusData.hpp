/**
 * @file BusData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for EMT buses.
 */

#pragma once

#include <cstddef>
#include <tuple>

#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Parameters of a `Bus`
    enum class BusParameters : size_t
    {
      N,  ///< Number of phases
      kv, ///< Base voltage [kV]
    };

    /// Internal variables of a `Bus`
    enum class BusInternalVariables : size_t
    {
      v, ///< Voltage of each phase [V]
    };

    /// Initial values of a `Bus`
    enum class BusInitialValues : size_t
    {
      v, ///< Bus voltage
    };

    /// Data of a `Bus`
    template <typename RealT, typename IdxT>
    struct BusData
    {
      using Parameters    = BusParameters;
      using InitialValues = BusInitialValues;

      IdxT  N{0};
      RealT kv{ZERO<RealT>};

      std::map<InitialValues, InitialValue<RealT>> initial_values;

      static constexpr std::tuple PARAMETERS{Parameter{Parameters::N, &BusData::N}, Parameter{Parameters::kv, &BusData::kv}};
    };

    /// Type of the manifest of a `Bus`
    using BusManifest = ComponentManifest<BusParameters, Utilities::EmptyEnum, Utilities::EmptyEnum, Utilities::EmptyEnum, BusInternalVariables, BusInitialValues>;

    /// Units, symbols and descriptions of a `Bus`
    inline constexpr BusManifest BUS_MANIFEST{
        .class_name     = "Bus",
        .description    = "Polyphase bus",
        .parameters     = {{
            {BusParameters::N, "-", "N", "Number of phases"},
            {BusParameters::kv, "kV", "V^\\mathrm{base}", "Base voltage"},
        }},
        .buses          = {},
        .inputs         = {},
        .outputs        = {},
        .variables      = {{
            {BusInternalVariables::v, "V", "Bus voltage"},
        }},
        .initial_values = {{
            {BusInitialValues::v, "V", "Bus voltage"},
        }},
    };

    static_assert(BUS_MANIFEST.complete());
  } // namespace EMT
} // namespace GridKit
