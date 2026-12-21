#include "PartitionData.hpp"

#include <GridKit/Model/PhasorDynamics/InputFile.hpp>
#include <GridKit/Model/PhasorDynamics/Partition/PartitionDataJSONParser.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    PartitionData<size_t> parsePartitionData(std::istream& stream)
    {
      PartitionData<size_t> data;
      json::parse(stream).get_to(data);
      return data;
    }

    PartitionData<size_t> parsePartitionData(const std::filesystem::path& file_path)
    {
      return readInputFile(file_path).get<PartitionData<size_t>>();
    }
  } // namespace PhasorDynamics
} // namespace GridKit
