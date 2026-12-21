/**
 * @file LoadPQData.hpp
 * @brief Three-phase constant-power load.
 */

#pragma once

#include <tuple>

#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    enum class LoadPQParameters : size_t
    {
      P,
      Q,
      Vmin,
      Tv,
    };

    enum class LoadPQBuses : size_t
    {
      bus,
    };

    enum class LoadPQInternalVariables : size_t
    {
      i,
      vms,
    };

    enum class LoadPQInitialValues : size_t
    {
      i,
    };

    using LoadPQManifest = ComponentManifest<LoadPQParameters, LoadPQBuses, Utilities::EmptyEnum, Utilities::EmptyEnum, LoadPQInternalVariables, LoadPQInitialValues>;

    inline constexpr LoadPQManifest LOADPQ_MANIFEST{
        .class_name     = "LoadPQ",
        .description    = "Three-phase constant-power load",
        .parameters     = {{
            {LoadPQParameters::P, "W", "P", "Three-phase active demand"},
            {LoadPQParameters::Q, "var", "Q", "Three-phase reactive demand"},
            {LoadPQParameters::Vmin, "V", "V_{min}", "Line-to-line RMS voltage at the impedance transition"},
            {LoadPQParameters::Tv, "s", "T_v", "Voltage measurement time constant"},
        }},
        .buses          = {{
            {LoadPQBuses::bus, "Three-phase terminal"},
        }},
        .inputs         = {},
        .outputs        = {},
        .variables      = {{
            {LoadPQInternalVariables::i, "A", "Phase current injections"},
            {LoadPQInternalVariables::vms, "V^2", "Filtered squared line-to-line voltage"},
        }},
        .initial_values = {{
            {LoadPQInitialValues::i, "A", "Phase current injections"},
        }},
    };
    static_assert(LOADPQ_MANIFEST.complete());

    template <typename RealT, typename IdxT>
    struct LoadPQData
    {
      using Parameters = LoadPQParameters;

      using InitialValues = LoadPQInitialValues;
      std::map<InitialValues, InitialValue<RealT>> initial_values;

      RealT P{};
      RealT Q{};
      RealT Vmin{};
      RealT Tv{};

      static constexpr std::tuple PARAMETERS{Parameter{Parameters::P, &LoadPQData::P},
                                             Parameter{Parameters::Q, &LoadPQData::Q},
                                             Parameter{Parameters::Tv, &LoadPQData::Tv},
                                             Parameter{Parameters::Vmin, &LoadPQData::Vmin}};
    };

  } // namespace EMT
} // namespace GridKit
