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

    /// Outputs of a `LoadRLC`
    enum class LoadRLCOutputs : size_t
    {
      i, ///< Current injection into the bus [A]
    };

    /// Parameters of a `LoadRLC`
    enum class LoadRLCParameters : size_t
    {
      N, ///< Number of phases
      R, ///< Resistance by phase [ohm]
      L, ///< Inductance by phase [H]
      C, ///< Capacitance by phase [F]
    };

    /// Internal variables of a `LoadRLC`
    enum class LoadRLCInternalVariables : size_t
    {
      i_l, ///< Inductor current injection of each phase with an inductor, in phase order [A]
    };

    enum class LoadRLCInitialValues : size_t
    {
      i,
    };

    /// Data of a `LoadRLC`
    template <typename RealT, typename IdxT>
    struct LoadRLCData
    {
      using InitialValues = LoadRLCInitialValues;
      std::map<InitialValues, InitialValue<RealT>> initial_values;

      using Parameters  = LoadRLCParameters;
      using PhaseValues = std::vector<std::optional<RealT>>; ///< No value for an absent branch

      IdxT                       N{0};
      std::optional<PhaseValues> R;
      std::optional<PhaseValues> L;
      std::optional<PhaseValues> C;

      static constexpr std::tuple PARAMETERS{Parameter{Parameters::N, &LoadRLCData::N},
                                             Parameter{Parameters::R, &LoadRLCData::R},
                                             Parameter{Parameters::L, &LoadRLCData::L},
                                             Parameter{Parameters::C, &LoadRLCData::C}};
    };

    /// Type of the manifest of a `LoadRLC`
    using LoadRLCManifest = ComponentManifest<LoadRLCParameters, LoadRLCBuses, Utilities::EmptyEnum, LoadRLCOutputs, LoadRLCInternalVariables, LoadRLCInitialValues>;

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
        .outputs        = {{
            {LoadRLCOutputs::i, "Current injection into the bus"},
        }},
        .variables      = {{
            {LoadRLCInternalVariables::i_l, "A", "Inductor current injection of each phase with an inductor"},
        }},
        .initial_values = {{
            {LoadRLCInitialValues::i, "A", "Phase currents injected into the bus"},
        }},
    };

    static_assert(LOADRLC_MANIFEST.complete());
  } // namespace EMT
} // namespace GridKit
