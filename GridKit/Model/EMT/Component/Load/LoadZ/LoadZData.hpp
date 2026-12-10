/**
 * @file LoadZData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for EMT impedance loads.
 */

#pragma once

#include <cstddef>
#include <tuple>

#include <GridKit/Model/EMT/ComponentData.hpp>
#include <GridKit/Model/EMT/Operators/Rational/VectorFit/VectorFitData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Buses of a `LoadZ`, each of size N
    enum class LoadZBuses : size_t
    {
      bus, ///< Bus of the load
    };

    /// Parameters of a `LoadZ`
    enum class LoadZParameters : size_t
    {
      N, ///< \f$N\f$ Number of phases
      Z, ///< \f$\mathbf{z}\f$ Impedance, N by N
    };

    /// Internal variables of a `LoadZ`, each of size N
    enum class LoadZInternalVariables : size_t
    {
      i, ///< \f$\mathbf{i}\f$ Current injection into the bus [A]
    };

    /// Data of a `LoadZ`
    template <typename RealT, typename IdxT>
    struct LoadZData
    {
      using Parameters = LoadZParameters;

      IdxT                       N{0};
      VectorFitData<RealT, IdxT> Z;

      static constexpr std::tuple PARAMETERS{Parameter{Parameters::N, &LoadZData::N}, Parameter{Parameters::Z, &LoadZData::Z}};
    };

    /// Type of the manifest of a `LoadZ`
    using LoadZManifest = ComponentManifest<LoadZParameters, LoadZBuses, Utilities::EmptyEnum, Utilities::EmptyEnum, LoadZInternalVariables>;

    /// Units, symbols and descriptions of a `LoadZ`
    inline constexpr LoadZManifest LOADZ_MANIFEST{
        .class_name  = "LoadZ",
        .description = "N-phase impedance load",
        .parameters  = {{
            {LoadZParameters::N, "-", "N", "Number of phases"},
            {LoadZParameters::Z, "\\Omega", "\\mathbf{z}", "Impedance, N by N"},
        }},
        .buses       = {{
            {LoadZBuses::bus, "Bus of the load"},
        }},
        .inputs      = {},
        .outputs     = {},
        .variables   = {{
            {LoadZInternalVariables::i, "A", "Current injection into the bus"},
        }},
    };

    static_assert(LOADZ_MANIFEST.complete());
  } // namespace EMT
} // namespace GridKit
