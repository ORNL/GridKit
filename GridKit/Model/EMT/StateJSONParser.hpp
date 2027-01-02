/**
 * @file StateJSONParser.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief JSON parsing of EMT operating points.
 */

#pragma once

#include <charconv>
#include <cmath>
#include <format>
#include <numbers>
#include <stdexcept>
#include <utility>

#include <nlohmann/json.hpp>

#include <GridKit/Model/EMT/StateData.hpp>

namespace GridKit
{
  namespace EMT
  {
    using json = nlohmann::json;

    /// Read a vector of constants or of peak phasors of angular frequency `omega`.
    template <typename real_type>
    InitialValue<real_type> readInitialValue(const json&        entries,
                                             real_type          omega,
                                             const std::string& name)
    {
      using RealT       = real_type;
      const auto number = [&name](const json& value)
      {
        if (!value.is_number() || !std::isfinite(value.get<RealT>()))
        {
          throw std::invalid_argument(std::format("{} needs finite numbers", name));
        }
        return value.get<RealT>();
      };

      InitialValue<RealT> result;
      if (!entries.is_array() || entries.empty())
      {
        throw std::invalid_argument(std::format("{} needs a nonempty array", name));
      }
      if (entries.front().is_array())
      {
        result.omega = omega;
        if (omega == ZERO<RealT>)
        {
          throw std::invalid_argument(
              std::format("{} needs the frequency of the state", name));
        }
      }
      for (const auto& entry : entries)
      {
        if (result.omega == ZERO<RealT>)
        {
          result.values.push_back({number(entry), ZERO<RealT>});
        }
        else if (entry.is_array() && entry.size() == 2)
        {
          result.values.push_back({number(entry[0]), number(entry[1])});
        }
        else
        {
          throw std::invalid_argument(
              std::format("{} needs pairs of real and imaginary parts", name));
        }
      }
      return result;
    }

    /// JSON parser function implementation for the `StateData` type
    ///
    /// See `INPUT_FORMAT.md` for more information
    template <typename real_type, typename index_type>
    void from_json(const json& input, StateData<real_type, index_type>& state)
    {
      real_type omega{};
      if (input.contains("frequency"))
      {
        const auto& frequency = input.at("frequency");
        if (!frequency.is_number())
        {
          throw std::invalid_argument("Expected a numeric state frequency");
        }
        omega = TWO<real_type> * std::numbers::pi_v<real_type>
                * frequency.template get<real_type>();
        if (!std::isfinite(omega) || omega <= ZERO<real_type>)
        {
          throw std::invalid_argument("State frequency must be finite and positive");
        }
      }

      StateData<real_type, index_type> result;
      for (const auto& [key, values] : input.at("buses").get_ref<const json::object_t&>())
      {
        index_type id{};
        const auto end          = key.data() + key.size();
        const auto [ptr, error] = std::from_chars(key.data(), end, id);
        if (error != std::errc{} || ptr != end || key != std::to_string(id))
        {
          throw std::invalid_argument("Invalid state bus number: " + key);
        }
        if (values.size() != 1 || !values.contains("v"))
        {
          throw std::invalid_argument("Expected initial voltage for bus " + key);
        }
        result.buses[id].v = readInitialValue(
            values.at("v"), omega, "Bus_" + key + ": v");
      }
      const auto& devices = input.at("devices").get_ref<const json::object_t&>();
      for (const auto& [id, values] : devices)
      {
        if (!values.is_object())
        {
          throw std::invalid_argument("Expected initial values for device " + id);
        }
        auto& device = result.devices[id];
        for (const auto& [name, value] : values.items())
        {
          device.emplace(name, readInitialValue(value, omega, id + ": " + name));
        }
      }
      state = std::move(result);
    }
  } // namespace EMT
} // namespace GridKit
