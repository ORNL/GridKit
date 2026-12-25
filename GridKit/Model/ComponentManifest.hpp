/**
 * @file ComponentManifest.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Manifest entries describing the parameters, ports and variables of a model.
 */

#pragma once

#include <array>
#include <cstddef>
#include <string_view>

#include <GridKit/Utilities/Enum.hpp>

namespace GridKit
{
  namespace Model
  {
    /// Manifest entry describing one parameter
    template <Utilities::SizedEnum enum_type>
    struct ParameterEntry
    {
    private:
      using EnumT = enum_type;

    public:
      EnumT            key;
      std::string_view units;
      std::string_view symbol;
      std::string_view description;

      constexpr std::string_view name() const
      {
        return Utilities::enum_name(key);
      }
    };

    /// Manifest entry describing one bus or signal port
    template <Utilities::SizedEnum enum_type>
    struct PortEntry
    {
    private:
      using EnumT = enum_type;

    public:
      EnumT            key;
      std::string_view description;

      constexpr std::string_view name() const
      {
        return Utilities::enum_name(key);
      }
    };

    /// Manifest entry describing one monitored variable
    template <Utilities::SizedEnum enum_type>
    struct MonitorEntry
    {
    private:
      using EnumT = enum_type;

    public:
      EnumT            key;
      std::string_view units;
      std::string_view description;

      constexpr std::string_view name() const
      {
        return Utilities::enum_name(key);
      }
    };

    /// Manifest entry describing one initial value
    template <Utilities::SizedEnum enum_type>
    struct InitialValueEntry
    {
    private:
      using EnumT = enum_type;

    public:
      EnumT            key;
      std::string_view units;
      std::string_view description;

      constexpr std::string_view name() const
      {
        return Utilities::enum_name(key);
      }
    };

    /// True when every enumeration value has a described entry in enumeration order, false otherwise
    template <typename entry_type, std::size_t N>
    consteval bool entriesComplete(const std::array<entry_type, N>& entries)
    {
      for (std::size_t i = 0; i < N; ++i)
      {
        const auto& entry = entries[i];
        if (static_cast<std::size_t>(entry.key) != i || entry.description.empty())
        {
          return false;
        }
      }
      return true;
    }

    /// Units, symbols and descriptions of a model
    template <Utilities::SizedEnum parameters_type,
              Utilities::SizedEnum buses_type,
              Utilities::SizedEnum inputs_type,
              Utilities::SizedEnum outputs_type,
              Utilities::SizedEnum monitors_type,
              Utilities::SizedEnum initial_values_type,
              Utilities::SizedEnum ratings_type = Utilities::EmptyEnum>
    struct ComponentManifest
    {
    private:
      using ParametersT    = parameters_type;
      using BusesT         = buses_type;
      using InputsT        = inputs_type;
      using OutputsT       = outputs_type;
      using MonitorsT      = monitors_type;
      using InitialValuesT = initial_values_type;
      using RatingsT       = ratings_type;

      template <typename entry_type, typename enum_type>
      using TableT = std::array<entry_type, Utilities::enum_size<enum_type>()>;

    public:
      std::string_view                                          class_name;
      std::string_view                                          description;
      TableT<ParameterEntry<ParametersT>, ParametersT>          parameters;
      TableT<ParameterEntry<RatingsT>, RatingsT>                ratings{};
      TableT<PortEntry<BusesT>, BusesT>                         buses;
      TableT<PortEntry<InputsT>, InputsT>                       inputs;
      TableT<PortEntry<OutputsT>, OutputsT>                     outputs;
      TableT<MonitorEntry<MonitorsT>, MonitorsT>                monitors;
      TableT<InitialValueEntry<InitialValuesT>, InitialValuesT> initial_values;

      /// Every table is complete and each signal port has an initial value of the same name.
      consteval bool complete() const
      {
        for (const auto& input : inputs)
        {
          if (!Utilities::enum_cast<InitialValuesT>(input.name()))
          {
            return false;
          }
        }
        for (const auto& output : outputs)
        {
          if (!Utilities::enum_cast<InitialValuesT>(output.name()))
          {
            return false;
          }
        }
        return !class_name.empty() && !description.empty() && entriesComplete(parameters)
               && entriesComplete(ratings) && Utilities::enum_names_distinct<ParametersT, RatingsT>()
               && entriesComplete(buses) && entriesComplete(inputs)
               && entriesComplete(outputs) && entriesComplete(monitors)
               && entriesComplete(initial_values);
      }
    };
  } // namespace Model
} // namespace GridKit
