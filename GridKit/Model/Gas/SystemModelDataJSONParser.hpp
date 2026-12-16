#pragma once

#include <functional>
#include <unordered_map>

#include <GridKit/Model/Gas/SystemModelData.hpp>
#include <GridKit/Model/PhasorDynamics/ComponentDataJSONParser.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNodeDataJSONParser.hpp>

namespace GridKit::Gas
{
  using json = nlohmann::json;

  template <typename RealT, typename IdxT>
  void from_json(const json& j, PipeData<RealT, IdxT>& pipe)
  {
    std::stringstream context;
    PhasorDynamics::readComponentData(j, pipe, context);
    for (const auto& port : j.at("ports").items())
    {
      const auto node = Utilities::enum_cast<PipeNodes>(port.key());
      if (!node)
      {
        throw std::invalid_argument("Invalid pipe node: " + port.key() + context.str());
      }
      port.value().get_to(pipe.nodes[*node]);
    }
  }

  template <typename RealT, typename IdxT>
  void from_json(const json& j, SystemModelData<RealT, IdxT>& sm)
  {
    const auto& params = j.at("params");
    params.at("pressure_base").get_to(sm.pressure_base);
    params.at("mass_flow_base").get_to(sm.mass_flow_base);
    if (j.contains("signals"))
    {
      j.at("signals").get_to(sm.signal);
    }

    using DeviceReader = std::function<void(const json&)>;
    std::unordered_map<std::string_view, DeviceReader> readers;

    auto add_reader = [&]<typename DataT>(const auto& manifest, std::vector<DataT>& instances)
    {
      readers.emplace(manifest.class_name, [&instances](const json& device)
                      { instances.push_back(device.get<DataT>()); });
    };
    visitDeviceData(add_reader, sm);

    for (const auto& device : j.at("devices"))
    {
      const auto& name   = device.at("class").get_ref<const std::string&>();
      const auto  reader = readers.find(name);
      if (reader == readers.end())
      {
        throw std::invalid_argument("Unknown gas device: " + name);
      }
      reader->second(device);
    }
  }
} // namespace GridKit::Gas
