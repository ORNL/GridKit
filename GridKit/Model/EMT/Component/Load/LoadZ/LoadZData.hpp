/**
 * @file LoadZData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for EMT impedance loads.
 */

#pragma once

#include <algorithm>
#include <cstddef>
#include <stdexcept>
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
      q, ///< Integral of the current injection for each pole at zero, at DC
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

      /// At DC each zero pole needs one current integral per phase.
      void validateInitialValues(const decltype(initial_values)& values) const
      {
        const auto& i     = requireInitialValue(values, InitialValues::i, N);
        const auto  count = i.omega == ZERO<RealT> ? static_cast<size_t>(std::ranges::count(Z.poles, Pair<RealT>{})) : 0;
        if (count == 0)
        {
          if (values.contains(InitialValues::q))
          {
            throw std::invalid_argument("Initial value 'q' applies only to zero poles at DC");
          }
        }
        else if (requireInitialValue(values, InitialValues::q, N * count).omega != ZERO<RealT>)
        {
          throw std::invalid_argument("Initial value 'q' requires constants");
        }
      }

      static constexpr std::tuple PARAMETERS{Parameter{Parameters::N, &LoadZData::N}, Parameter{Parameters::Z, &LoadZData::Z}};
    };

    /// Type of the manifest of a `LoadZ`
    using LoadZManifest = ComponentManifest<LoadZParameters, LoadZBuses, Utilities::EmptyEnum, LoadZSignalOutputs, LoadZMonitorableVariables, LoadZInitialValues>;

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
        .outputs        = {{
            {LoadZSignalOutputs::i, "Current injection into the bus"},
        }},
        .monitors       = {{
            {LoadZMonitorableVariables::i, "A", "Current injection into the bus"},
        }},
        .initial_values = {{
            {LoadZInitialValues::i, "A", "Current injection into the bus"},
            {LoadZInitialValues::q, "C", "Integral of the current injection for each pole at zero, at DC"},
        }},
    };

    static_assert(LOADZ_MANIFEST.complete());
  } // namespace EMT
} // namespace GridKit
