/**
 * @file SystemModelDataJSONParser.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief JSON parsing of EMT cases.
 */

#pragma once

#include <exception>
#include <format>
#include <stdexcept>
#include <string>
#include <type_traits>

#include <nlohmann/json.hpp>

#include <GridKit/Model/EMT/ComponentDataJSONParser.hpp>
#include <GridKit/Model/EMT/ComponentLibrary.hpp>
#include <GridKit/Model/EMT/SystemModelData.hpp>

namespace GridKit
{
  namespace EMT
  {
    using json = nlohmann::json;

    /// The caller sets the id before reading the parameters.
    template <typename RealT, typename IdxT>
    void from_json(const json& j, DeviceData<RealT, IdxT>& device)
    {
      const auto device_class = j.at("class").get<std::string>();
      bool       found        = false;
      ComponentLibrary<RealT, IdxT>::forEach(
          [&]<typename ModelT>(std::type_identity<ModelT>, const auto& manifest)
          {
            if (manifest.class_name == device_class)
            {
              try
              {
                auto& data = device.model.template emplace<typename ModelT::ModelDataT>();
                if (j.contains("params"))
                {
                  j.at("params").get_to(data);
                }
                found = true;
              }
              catch (const std::exception& error)
              {
                throw std::invalid_argument(std::format("{}: {}: {}", device.id, device_class, error.what()));
              }
            }
          });
      if (!found)
      {
        throw std::invalid_argument(std::format("{}: unknown class '{}'", device.id, device_class));
      }

      const json ports = j.value("ports", json::object());
      for (const auto& [name, number] : ports.items())
      {
        auto& port = device.ports[name];
        if (number.is_array())
        {
          if (number.size() != 2)
          {
            throw std::invalid_argument(std::format("{}: port '{}' needs a bus and one of its phases", device.id, name));
          }
          port.number = readIndex<IdxT>(number.at(0), name);
          port.phase  = readIndex<IdxT>(number.at(1), name);
        }
        else
        {
          port.number = readIndex<IdxT>(number, name);
        }
      }
      device.mon = j.value("mon", device.mon);
    }

    template <typename RealT, typename IdxT>
    void from_json(const json& j, SystemModelData<RealT, IdxT>& data)
    {
      j.at("params").at("freq_base").get_to(data.freq_base);
      j.at("params").at("va_base").get_to(data.va_base);

      for (const auto& entry : j.at("buses"))
      {
        auto& bus = data.buses.emplace_back();
        bus.id    = std::to_string(readIndex<IdxT>(entry.at("number"), "bus number"));
        entry.get_to(bus);
      }
      for (const auto& entry : j.at("devices"))
      {
        auto& device = data.devices.emplace_back();
        entry.at("id").get_to(device.id);
        entry.get_to(device);
      }
    }
  } // namespace EMT
} // namespace GridKit
