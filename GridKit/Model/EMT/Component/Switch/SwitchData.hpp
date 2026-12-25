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

    /// Parameters of a `Switch`
    enum class SwitchParameters : size_t
    {
      N, ///< Number of phases
    };

    /// Signal inputs of a `Switch`
    enum class SwitchSignalInputs : size_t
    {
      open, ///< Command by phase, 1 open and 0 closed
    };

    /// Monitorable variables of a `Switch`
    enum class SwitchMonitorableVariables : size_t
    {
      i12, ///< Series current from terminal 1 to terminal 2 [A]
    };

    /// Initial values of a `Switch`
    enum class SwitchInitialValues : size_t
    {
      i12,  ///< Series current from terminal 1 to terminal 2
      open, ///< Command by phase, 1 open and 0 closed
    };

    /// Data of a `Switch`
    template <typename RealT, typename IdxT>
    struct SwitchData
    {
      using Parameters    = SwitchParameters;
      using InitialValues = SwitchInitialValues;

      IdxT N{0};

      std::map<InitialValues, InitialValue<RealT>> initial_values;

      void validateInitialValues(const decltype(initial_values)& values) const
      {
        requireInitialValue(values, InitialValues::i12, N);
        requireInitialValue(values, InitialValues::open, N);
      }

      static constexpr std::tuple PARAMETERS{Parameter{Parameters::N, &SwitchData::N}};
    };

    /// Type of the manifest of a `Switch`
    using SwitchManifest = ComponentManifest<SwitchParameters, SwitchBuses, SwitchSignalInputs, Utilities::EmptyEnum, SwitchMonitorableVariables, SwitchInitialValues>;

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
            {SwitchSignalInputs::open, "Command by phase, 1 open and 0 closed"},
        }},
        .outputs        = {},
        .monitors       = {{
            {SwitchMonitorableVariables::i12, "A", "Series current from terminal 1 to terminal 2"},
        }},
        .initial_values = {{
            {SwitchInitialValues::i12, "A", "Series current from terminal 1 to terminal 2"},
            {SwitchInitialValues::open, "-", "Command by phase, 1 open and 0 closed"},
        }},
    };

    static_assert(SWITCH_MANIFEST.complete());
  } // namespace EMT
} // namespace GridKit
