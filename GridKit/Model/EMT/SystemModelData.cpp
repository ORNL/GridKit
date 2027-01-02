/**
 * @file SystemModelData.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT system data from JSON case files.
 */

#include "SystemModelData.hpp"

#include <format>
#include <fstream>
#include <set>
#include <stdexcept>

#include <GridKit/Model/EMT/SystemModelDataJSONParser.hpp>
#include <GridKit/Utilities/String.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Validate connections for both JSON and programmatic cases.
     *
     * Signal outlets can follow their readers in the case.
     */
    template <typename real_type, typename index_type>
    void SystemModelData<real_type, index_type>::checkConnections() const
    {
      std::set<IdxT> numbers;
      for (const auto& data : bus)
      {
        if (!numbers.insert(data.bus_id).second)
        {
          throw std::invalid_argument(std::format("Duplicate bus {}", data.bus_id));
        }
      }

      std::set<std::string> ids;
      std::set<IdxT>        sources;
      for (const auto& data : device)
      {
        const auto& id = data.disambiguation_string;
        if (id.empty() || !Utilities::isValidIdentifier(id))
        {
          throw std::invalid_argument(std::format("Invalid device ID '{}'", id));
        }
        if (!ids.insert(id).second)
        {
          throw std::invalid_argument(std::format("Duplicate device ID '{}'", id));
        }
        for (const auto& [port, signal] : data.signal_outputs)
        {
          if (!sources.insert(signal).second)
          {
            throw std::invalid_argument(
                std::format("Multiple sources for signal {}", signal));
          }
        }
      }
      for (const auto& data : device)
      {
        for (const auto& [port, signal] : data.signal_inputs)
        {
          if (!sources.contains(signal))
          {
            throw std::invalid_argument(std::format("No source for signal {}", signal));
          }
        }
      }
    }

    template struct SystemModelData<double, size_t>;

    SystemModelData<double, size_t> parseSystemModelData(std::istream& stream)
    {
      return json::parse(stream).get<SystemModelData<double, size_t>>();
    }

    SystemModelData<double, size_t> parseSystemModelData(const std::filesystem::path& file)
    {
      std::ifstream stream(file);
      if (!stream)
      {
        throw std::runtime_error("Could not open file " + file.string());
      }
      return parseSystemModelData(stream);
    }
  } // namespace EMT
} // namespace GridKit
