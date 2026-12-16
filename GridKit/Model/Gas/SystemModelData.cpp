#include <fstream>

#include <GridKit/Model/PhasorDynamics/SystemModelDataJSONParser.hpp>

#include "CoupledSystemModelData.hpp"
#include "SystemModelDataJSONParser.hpp"

namespace GridKit::Gas
{
  namespace
  {
    std::ifstream openFile(const std::filesystem::path& file)
    {
      std::ifstream stream(file);
      if (!stream)
      {
        throw std::runtime_error("Could not open file: " + file.string());
      }
      return stream;
    }
  } // namespace

  SystemModelData<> parseSystemModelData(std::istream& stream)
  {
    return json::parse(stream).get<SystemModelData<>>();
  }

  SystemModelData<> parseSystemModelData(const std::filesystem::path& file)
  {
    auto stream = openFile(file);
    return parseSystemModelData(stream);
  }

  static void applyGasState(const json& state, SystemModelData<>& data)
  {
    const auto& devices = state.at("devices");
    visitDeviceData([&](const auto&, auto& instances)
                    { PhasorDynamics::applyDeviceState(devices, instances); },
                    data);
  }

  void applyState(const std::filesystem::path& file, SystemModelData<>& data)
  {
    applyGasState(json::parse(openFile(file)), data);
  }

  CoupledSystemModelData parseCoupledSystemModelData(const std::filesystem::path& file)
  {
    auto                   input = json::parse(openFile(file));
    CoupledSystemModelData data;
    if (!input.at("params").contains("pressure_base"))
    {
      input.get_to(data.electrical);
      return data;
    }

    auto& gas = data.gas.emplace();
    if (!input.contains("buses"))
    {
      input.get_to(gas);
      data.electrical.signal          = std::move(gas.signal);
      data.electrical.constant_source = std::move(gas.constant_source);
      return data;
    }

    // Read gas devices first. Both networks share the electrical system's signals.
    readBases(input.at("params"), gas);
    auto readers = deviceReaders(gas);
    readers.erase(PhasorDynamics::CONSTANT_SIGNAL_SOURCE_MANIFEST.class_name);
    const auto read_gas = [&](const json& device)
    {
      const auto reader = readers.find(device.at("class").get_ref<const std::string&>());
      if (reader == readers.end())
      {
        return false;
      }
      reader->second(device);
      return true;
    };
    std::erase_if(input.at("devices").get_ref<json::array_t&>(), read_gas);
    input.get_to(data.electrical);
    return data;
  }

  void applyState(const std::filesystem::path& file, CoupledSystemModelData& data)
  {
    const auto state = json::parse(openFile(file));
    if (!data.gas || !data.electrical.bus.empty() || !data.electrical.subsystems.empty())
    {
      PhasorDynamics::applyState(state, data.electrical);
    }
    if (data.gas)
    {
      applyGasState(state, *data.gas);
    }
  }
} // namespace GridKit::Gas
