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
    /// Buses of a `LoadZ`
    enum class LoadZBuses : size_t
    {
      bus, ///< Bus of the load
    };

    /// Parameters of a `LoadZ`
    enum class LoadZParameters : size_t
    {
      N, ///< Number of phases
      Z, ///< Impedance matrix with one row and column per phase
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
    };

    /// Data of a `LoadZ`
    template <typename RealT, typename IdxT>
    struct LoadZData
    {
      using Parameters    = LoadZParameters;
      using InitialValues = LoadZInitialValues;

      IdxT                       N{0};
      VectorFitData<RealT, IdxT> Z;

      std::map<InitialValues, InitialValue<RealT>> initial_values;

      static constexpr std::tuple PARAMETERS{Parameter{Parameters::N, &LoadZData::N}, Parameter{Parameters::Z, &LoadZData::Z}};
    };

    /// Type of the manifest of a `LoadZ`
    using LoadZManifest = ComponentManifest<LoadZParameters, LoadZBuses, Utilities::EmptyEnum, Utilities::EmptyEnum, LoadZMonitorableVariables, LoadZInitialValues>;

    /// Units, symbols and descriptions of a `LoadZ`
    inline constexpr LoadZManifest LOADZ_MANIFEST{
        .class_name     = "LoadZ",
        .description    = "Polyphase impedance load",
        .parameters     = {{
            {LoadZParameters::N, "-", "N", "Number of phases"},
            {LoadZParameters::Z, "\\Omega", "\\mathbf{z}", "Impedance matrix with one row and column per phase"},
        }},
        .buses          = {{
            {LoadZBuses::bus, "Bus of the load"},
        }},
        .inputs         = {},
        .outputs        = {},
        .monitors       = {{
            {LoadZMonitorableVariables::i, "A", "Current injection into the bus"},
        }},
        .initial_values = {{
            {LoadZInitialValues::i, "A", "Current injection into the bus"},
        }},
    };

    static_assert(LOADZ_MANIFEST.complete());
  } // namespace EMT
} // namespace GridKit
