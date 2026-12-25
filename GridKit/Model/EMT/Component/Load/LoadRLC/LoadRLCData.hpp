/**
 * @file LoadRLCData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for EMT parallel RLC loads.
 */

#pragma once

#include <cstddef>
#include <optional>
#include <tuple>
#include <vector>

#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Buses of a `LoadRLC`
    enum class LoadRLCBuses : size_t
    {
      bus, ///< Bus of the load
    };

    /// Parameters of a `LoadRLC`
    enum class LoadRLCParameters : size_t
    {
      N, ///< Number of phases
      R, ///< Resistance by phase [ohm]
      L, ///< Inductance by phase [H]
      C, ///< Capacitance by phase [F]
    };

    /// Monitorable variables of a `LoadRLC`
    enum class LoadRLCMonitorableVariables : size_t
    {
      i_l, ///< Inductor current injection of each phase with an inductor, in phase order [A]
      i,   ///< Current injection into the bus [A]
    };

    /// Initial values of a `LoadRLC`
    enum class LoadRLCInitialValues : size_t
    {
      i, ///< Current injection into the bus
    };

    /// Data of a `LoadRLC`
    template <typename RealT, typename IdxT>
    struct LoadRLCData
    {
      using Parameters    = LoadRLCParameters;
      using InitialValues = LoadRLCInitialValues;
      using PhaseValues   = std::vector<std::optional<RealT>>; ///< No value for an absent branch

      IdxT                       N{0};
      std::optional<PhaseValues> R;
      std::optional<PhaseValues> L;
      std::optional<PhaseValues> C;

      std::map<InitialValues, InitialValue<RealT>> initial_values;

      void validateInitialValues(const decltype(initial_values)& values) const
      {
        requireInitialValue(values, InitialValues::i, N);
      }

      static constexpr std::tuple PARAMETERS{Parameter{Parameters::N, &LoadRLCData::N},
                                             Parameter{Parameters::R, &LoadRLCData::R},
                                             Parameter{Parameters::L, &LoadRLCData::L},
                                             Parameter{Parameters::C, &LoadRLCData::C}};
    };

    /// Type of the manifest of a `LoadRLC`
    using LoadRLCManifest = ComponentManifest<LoadRLCParameters, LoadRLCBuses, Utilities::EmptyEnum, Utilities::EmptyEnum, LoadRLCMonitorableVariables, LoadRLCInitialValues>;

    /// Units, symbols and descriptions of a `LoadRLC`
    inline constexpr LoadRLCManifest LOADRLC_MANIFEST{
        .class_name     = "LoadRLC",
        .description    = "Polyphase load with parallel RLC branches per phase",
        .parameters     = {{
            {LoadRLCParameters::N, "-", "N", "Number of phases"},
            {LoadRLCParameters::R, "\\Omega", "R_n", "Resistance by phase"},
            {LoadRLCParameters::L, "H", "L_n", "Inductance by phase"},
            {LoadRLCParameters::C, "F", "C_n", "Capacitance by phase"},
        }},
        .buses          = {{
            {LoadRLCBuses::bus, "Bus of the load"},
        }},
        .inputs         = {},
        .outputs        = {},
        .monitors       = {{
            {LoadRLCMonitorableVariables::i_l, "A", "Inductor current injection of each phase with an inductor"},
            {LoadRLCMonitorableVariables::i, "A", "Current injection into the bus"},
        }},
        .initial_values = {{
            {LoadRLCInitialValues::i, "A", "Current injection into the bus"},
        }},
    };

    static_assert(LOADRLC_MANIFEST.complete());
  } // namespace EMT
} // namespace GridKit
