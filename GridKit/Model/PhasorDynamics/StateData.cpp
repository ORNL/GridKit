#include <fstream>

#include <GridKit/Model/PhasorDynamics/StateJSONParser.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    StateData<> parseState(const std::filesystem::path& file)
    {
      std::ifstream stream(file);
      if (!stream)
      {
        throw std::runtime_error("Could not open file: " + file.string());
      }
      return nlohmann::json::parse(stream).get<StateData<>>();
    }
  } // namespace PhasorDynamics
} // namespace GridKit
