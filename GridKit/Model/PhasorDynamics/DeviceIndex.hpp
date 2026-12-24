#pragma once

#include <optional>
#include <stdexcept>
#include <string_view>
#include <unordered_map>

#include <GridKit/Model/PhasorDynamics/DeviceLibrary.hpp>

namespace GridKit::PhasorDynamics
{
  /// Case parsing and system assembly use the same position in the library.
  template <typename ScalarT, typename IdxT>
  std::optional<size_t> deviceIndex(std::string_view name)
  {
    static const auto positions = []
    {
      const auto                                   library = deviceLibrary<ScalarT, IdxT>();
      std::unordered_map<std::string_view, size_t> result;
      result.reserve(library.size());
      for (size_t i = 0; i < library.size(); ++i)
      {
        if (!result.emplace(library[i].manifest.class_name, i).second)
        {
          throw std::logic_error("Duplicate device class in PhasorDynamics library");
        }
      }
      return result;
    }();

    const auto it = positions.find(name);
    if (it == positions.end())
    {
      return std::nullopt;
    }
    return it->second;
  }
} // namespace GridKit::PhasorDynamics
