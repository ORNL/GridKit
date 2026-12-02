#include "SystemModelData.hpp"

#include <fstream>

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
      auto stream = std::ifstream(filePath);
      if (!stream)
      {
        std::stringstream ss;
        ss << "Could not open file: " << filePath;
        Log::error() << ss.str() << std::endl;
        throw std::runtime_error(ss.str());
      }
      return parseSystemModelData(stream);
    }

    void applyState(const std::filesystem::path& filePath, SystemModelData<double, size_t>& data)
    {
      auto stream = std::ifstream(filePath);
      if (!stream)
      {
        std::stringstream ss;
        ss << "Could not open file: " << filePath;
        Log::error() << ss.str() << std::endl;
        throw std::runtime_error(ss.str());
      }
      applyState(json::parse(stream), data);
    }

    void writeState(const std::filesystem::path& filePath, const SystemModelData<double, size_t>& data)
    {
      /// Version and revision of the state format that this writes
      constexpr double format_version{0.2};
      constexpr int    format_revision{0};
      constexpr int    indent{4};

      nlohmann::ordered_json state;
      state["header"]["format_version"]  = format_version;
      state["header"]["format_revision"] = format_revision;
      writeState(state, data);

      auto stream = std::ofstream(filePath);
      if (!stream)
      {
        std::stringstream ss;
        ss << "Could not open file: " << filePath;
        Log::error() << ss.str() << std::endl;
        throw std::runtime_error(ss.str());
      }
      stream << state.dump(indent) << '\n';
    }
  } // namespace PhasorDynamics
} // namespace GridKit
