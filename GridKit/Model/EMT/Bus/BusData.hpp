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
      N,  ///< \f$N\f$ Number of phases
      kv, ///< \f$V^\mathrm{base}\f$ Base voltage [kV]
    };

    /// Internal variables of a `Bus`, each of size N
    enum class BusInternalVariables : size_t
    {
      v, ///< \f$\mathbf{v}\f$ Bus voltage [V]
    };

    /// Data of a `Bus`
    template <typename RealT, typename IdxT>
    struct BusData
    {
      using Parameters = BusParameters;

      IdxT  N{0};
      RealT kv{ZERO<RealT>};

      static constexpr std::tuple PARAMETERS{Parameter{Parameters::N, &BusData::N}, Parameter{Parameters::kv, &BusData::kv}};
    };

    /// Type of the manifest of a `Bus`
    using BusManifest = ComponentManifest<BusParameters, Utilities::EmptyEnum, Utilities::EmptyEnum, Utilities::EmptyEnum, BusInternalVariables>;

    /// Units, symbols and descriptions of a `Bus`
    inline constexpr BusManifest BUS_MANIFEST{
        .class_name  = "Bus",
        .description = "N-phase bus",
        .parameters  = {{
            {BusParameters::N, "-", "N", "Number of phases"},
            {BusParameters::kv, "kV", "V^\\mathrm{base}", "Base voltage"},
        }},
        .buses       = {},
        .inputs      = {},
        .outputs     = {},
        .variables   = {{
            {BusInternalVariables::v, "V", "Bus voltage"},
        }},
    };

    static_assert(BUS_MANIFEST.complete());
  } // namespace EMT
} // namespace GridKit
