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
  } // namespace Model
} // namespace GridKit
