/**
 * @file ComponentDataJSONParser.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief JSON parsing of EMT component data.
 */

#pragma once

#include <concepts>
#include <format>
#include <stdexcept>
#include <string_view>
#include <tuple>
#include <utility>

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

    template <typename KeyT, typename DataT, typename MemberT>
    void readParameter(const json& value, KeyT key, const Parameter<KeyT, DataT, MemberT>& parameter, DataT& data)
    {
      if (parameter.key == key)
      {
        if constexpr (std::unsigned_integral<MemberT> && !std::same_as<MemberT, bool>)
        {
          data.*parameter.member = readIndex<MemberT>(value, Utilities::enum_name(key));
        }
        else
        {
          value.get_to(data.*parameter.member);
        }
      }
    }

    /// An omitted parameter keeps its default
    template <typename DataT>
      requires requires { DataT::PARAMETERS; }
    void from_json(const json& j, DataT& data)
    {
      for (const auto& [name, value] : j.items())
      {
        const auto key = Utilities::enumKey<typename DataT::Parameters>(name, "parameter", "params");
        std::apply([&](const auto&... parameter)
                   { (readParameter(value, key, parameter, data), ...); },
                   DataT::PARAMETERS);
      }
    }
  } // namespace EMT
} // namespace GridKit
