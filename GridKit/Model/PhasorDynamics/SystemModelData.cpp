#include "SystemModelData.hpp"

#include <GridKit/Model/PhasorDynamics/InputFile.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModelDataJSONParser.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    SystemModelData<double, size_t> parseSystemModelData(std::istream& stream)
    {
      SystemModelData<double, size_t> data(json::parse(stream));
      return data;
    }

    SystemModelData<double, size_t> parseSystemModelData(std::istream&& stream)
    {
      SystemModelData<double, size_t> data(json::parse(stream));
      return data;
    }

    SystemModelData<double, size_t> parseSystemModelData(const std::filesystem::path& filePath)
    {
      return readInputFile(filePath).get<SystemModelData<double, size_t>>();
    }

    void applyState(const std::filesystem::path& filePath, SystemModelData<double, size_t>& data)
    {
      applyState(readInputFile(filePath), data);
    }
  } // namespace PhasorDynamics
} // namespace GridKit
