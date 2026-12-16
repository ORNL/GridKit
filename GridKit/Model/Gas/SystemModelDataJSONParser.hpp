#pragma once

#include <functional>
#include <unordered_map>

#include <GridKit/Model/Gas/SystemModelData.hpp>
#include <GridKit/Model/PhasorDynamics/ComponentDataJSONParser.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNodeDataJSONParser.hpp>

namespace GridKit::Gas
{
  using json = nlohmann::json;

  template <PhasorDynamics::ModelData DataT>
    requires requires { typename DataT::Nodes; }
  void from_json(const json& j, DataT& device)
  {
    using IdxT = typename DataT::IdxT;
    std::stringstream context;
    PhasorDynamics::readComponentData(j, device, context);
    for (const auto& [name, value] : j.at("ports").items())
    {
      if (const auto node = Utilities::enum_cast<typename DataT::Nodes>(name))
      {
        value.get_to(device.nodes[*node]);
      }
      else if (const auto input = Utilities::enum_cast<typename DataT::SignalInputs>(name))
      {
        device.signal_inputs[*input] = PhasorDynamics::readSignalId<IdxT>(value);
      }
      else if (const auto output = Utilities::enum_cast<typename DataT::SignalOutputs>(name))
      {
        device.signal_outputs[*output] = PhasorDynamics::readSignalId<IdxT>(value);
      }
      else
      {
        throw std::invalid_argument("Invalid port: " + name + context.str());
      }
    }
  }

  template <typename RealT, typename IdxT>
  auto deviceReaders(SystemModelData<RealT, IdxT>& sm)
  {
    using DeviceReader = std::function<void(const json&)>;
    std::unordered_map<std::string_view, DeviceReader> readers;

    auto add_reader = [&]<typename DataT>(const auto& manifest, std::vector<DataT>& instances)
    {
      readers.emplace(manifest.class_name, [&instances](const json& device)
                      { instances.push_back(device.get<DataT>()); });
    };
    visitDeviceData(add_reader, sm);
    return readers;
  }

  template <typename RealT, typename IdxT>
  void readBases(const json& params, SystemModelData<RealT, IdxT>& sm)
  {
    params.at("pressure_base").get_to(sm.pressure_base);
    params.at("mass_flow_base").get_to(sm.mass_flow_base);
  }

  template <typename RealT, typename IdxT>
  void from_json(const json& j, SystemModelData<RealT, IdxT>& sm)
  {
    readBases(j.at("params"), sm);
    if (j.contains("signals"))
    {
      j.at("signals").get_to(sm.signal);
    }

    const auto readers = deviceReaders(sm);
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
