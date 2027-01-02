/**
 * @file SystemModelData.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Validation of EMT system connections.
 */

#include "SystemModelData.hpp"

#include <format>
#include <set>
#include <stdexcept>

#include <GridKit/Utilities/String.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Validate bus numbers, device IDs and signal connections.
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
  } // namespace EMT
} // namespace GridKit
