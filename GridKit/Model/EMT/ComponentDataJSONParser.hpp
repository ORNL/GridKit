/**
 * @file ComponentDataJSONParser.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief JSON parsing of EMT component data.
 */

#pragma once

#include <array>
#include <concepts>
#include <format>
#include <stdexcept>
#include <string_view>
#include <tuple>
#include <utility>
#include <vector>

#include <nlohmann/json.hpp>

#include <GridKit/Model/EMT/ComponentData.hpp>
#include <GridKit/Utilities/Enum.hpp>

namespace GridKit
{
  namespace EMT
  {
    using json = nlohmann::json;

    /// Read a nonnegative integer without truncation or wraparound.
    template <typename IdxT>
    IdxT readIndex(const json& value, std::string_view name)
    {
      if (!value.is_number_integer() || value < 0 || !std::in_range<IdxT>(value.get<json::number_unsigned_t>()))
      {
        throw std::invalid_argument(std::format("{} must be a nonnegative integer in range", name));
      }
      return value.get<IdxT>();
    }

    template <typename MemberT>
    void readParameterValue(const json& value, std::string_view name, MemberT& member)
    {
      if constexpr (std::unsigned_integral<MemberT> && !std::same_as<MemberT, bool>)
      {
        member = readIndex<MemberT>(value, name);
      }
      else if constexpr (std::signed_integral<MemberT>)
      {
        if (!value.is_number_integer()
            || (value.is_number_unsigned() ? !std::in_range<MemberT>(value.get<json::number_unsigned_t>())
                                           : !std::in_range<MemberT>(value.get<json::number_integer_t>())))
        {
          throw std::invalid_argument(std::format("{} must be an integer in range", name));
        }
        member = value.get<MemberT>();
      }
      else
      {
        value.get_to(member);
      }
    }

    /// Read a list of nonnegative integers with the same checks.
    template <std::unsigned_integral IdxT>
    void readParameterValue(const json& value, std::string_view name, std::vector<IdxT>& indices)
    {
      if (!value.is_array())
      {
        throw std::invalid_argument(std::format("{} must be an array of nonnegative integers", name));
      }
      indices.clear();
      for (const auto& index : value)
      {
        indices.push_back(readIndex<IdxT>(index, name));
      }
    }

    /// Read exactly `SIZE` entries.
    template <typename T, size_t SIZE>
    void readParameterValue(const json& value, std::string_view name, std::array<T, SIZE>& entries)
    {
      if (!value.is_array() || value.size() != SIZE)
      {
        throw std::invalid_argument(std::format("{} must be an array of {} values", name, SIZE));
      }
      value.get_to(entries);
    }

    /// True if `parameter` is named `name`, and then its member of `data` is read from `value`
    template <typename KeyT, typename OwnerT, typename MemberT, typename DataT>
    bool readParameter(const json& value, std::string_view name, const Parameter<KeyT, OwnerT, MemberT>& parameter, DataT& data)
    {
      if (Utilities::enum_name(parameter.key) != name)
      {
        return false;
      }
      readParameterValue(value, name, data.*parameter.member);
      return true;
    }

    /// An omitted parameter keeps its default
    template <typename DataT>
      requires requires { DataT::PARAMETERS; }
    void from_json(const json& j, DataT& data)
    {
      for (const auto& [name, value] : j.items())
      {
        const bool known = std::apply([&](const auto&... parameter)
                                      { return (readParameter(value, name, parameter, data) || ...); },
                                      DataT::PARAMETERS);
        if (!known)
        {
          throw std::invalid_argument(std::format("params: unknown parameter '{}'", name));
        }
      }
    }
  } // namespace EMT
} // namespace GridKit
