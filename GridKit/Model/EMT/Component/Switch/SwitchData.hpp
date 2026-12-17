/**
 * @file SwitchData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for EMT switches.
 */

#pragma once

#include <cstddef>
#include <tuple>

#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Buses of a `Switch`
    enum class SwitchBuses : size_t
    {
      bus1, ///< Bus at terminal 1
      bus2, ///< Bus at terminal 2
    };

    /// Inputs of a `Switch`
    enum class SwitchInputs : size_t
    {
      open, ///< Command by phase, 1 open and 0 closed
    };

    /// Parameters of a `Switch`
    enum class SwitchParameters : size_t
    {
      N, ///< Number of phases
    };

    /// Internal variables of a `Switch`
    enum class SwitchInternalVariables : size_t
    {
      i12, ///< Series current from terminal 1 to terminal 2 [A]
    };

    enum class SwitchInitialValues : size_t
    {
      i12,
      open,
    };

    /// Data of a `Switch`
    template <typename RealT, typename IdxT>
    struct SwitchData
    {
      using InitialValues = SwitchInitialValues;
      std::map<InitialValues, InitialValue<RealT>> initial_values;

      using Parameters = SwitchParameters;

      IdxT N{0};

      static constexpr std::tuple PARAMETERS{Parameter{Parameters::N, &SwitchData::N}};
    };

    /// Type of the manifest of a `Switch`
    using SwitchManifest = ComponentManifest<SwitchParameters, SwitchBuses, SwitchInputs, Utilities::EmptyEnum, SwitchInternalVariables, SwitchInitialValues>;

    /// Units, symbols and descriptions of a `Switch`
    inline constexpr SwitchManifest SWITCH_MANIFEST{
        .class_name     = "Switch",
        .description    = "Ideal polyphase switch between two buses",
        .parameters     = {{
            {SwitchParameters::N, "-", "N", "Number of phases"},
        }},
        .buses          = {{
            {SwitchBuses::bus1, "Bus at terminal 1"},
            {SwitchBuses::bus2, "Bus at terminal 2"},
        }},
        .inputs         = {{
            {SwitchInputs::open, "Command by phase, 1 open and 0 closed"},
        }},
        .outputs        = {},
        .variables      = {{
            {SwitchInternalVariables::i12, "A", "Series current from terminal 1 to terminal 2"},
        }},
        .initial_values = {{
            {SwitchInitialValues::i12, "A", "Phase currents from bus 1 to bus 2"},
            {SwitchInitialValues::open, "-", "Contact positions, 0 closed or 1 open"},
        }},
    };

    static_assert(SWITCH_MANIFEST.complete());
  } // namespace EMT
} // namespace GridKit
