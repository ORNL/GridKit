#include "SystemModelData.hpp"

#include <fstream>

#include <GridKit/Model/PhasorDynamics/SystemModelDataJSONParser.hpp>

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

  void applyState(const std::filesystem::path& file, SystemModelData<>& data)
  {
    const auto  state   = json::parse(openFile(file));
    const auto& devices = state.at("devices");
    visitDeviceData([&](const auto&, auto& instances)
                    { PhasorDynamics::applyDeviceState(devices, instances); },
                    data);
  }
} // namespace GridKit::Gas
