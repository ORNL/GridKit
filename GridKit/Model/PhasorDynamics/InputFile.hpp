#pragma once

#include <filesystem>
#include <fstream>
#include <stdexcept>

#include <nlohmann/json.hpp>

namespace GridKit::PhasorDynamics
{
  /// Decode each study input independently, using its own filename.
  inline nlohmann::json readInputFile(const std::filesystem::path& path)
  {
    std::ifstream input(path, std::ios::binary);
    if (!input)
    {
      throw std::runtime_error("Could not open input file: " + path.string());
    }

    if (path.extension() == ".msgpack")
    {
      return nlohmann::json::from_msgpack(input);
    }
    return nlohmann::json::parse(input);
  }
} // namespace GridKit::PhasorDynamics
