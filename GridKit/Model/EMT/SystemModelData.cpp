/**
 * @file SystemModelData.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT system data from JSON case and state files.
 */

#include "SystemModelData.hpp"

#include <format>
#include <fstream>
#include <map>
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
     * Signal outputs can follow their readers in the case. Each endpoint
     * supplies its own operating point when a state is present.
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

      std::set<std::string>                      ids;
      std::map<IdxT, const InitialValue<RealT>*> sources;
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
          const auto* value = data.initial_values.empty()
                                  ? nullptr
                                  : &data.initial_values.at(port);
          if (!sources.emplace(signal, value).second)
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
          const auto source = sources.find(signal);
          if (source == sources.end())
          {
            throw std::invalid_argument(std::format("No source for signal {}", signal));
          }
          if (!data.initial_values.empty() && source->second
              && !data.initial_values.at(port).matches(*source->second))
          {
            throw std::invalid_argument(
                std::format("{}: '{}' disagrees with the source of signal {}",
                            data.label(),
                            port,
                            signal));
          }
        }
      }
    }

    template struct SystemModelData<double, size_t>;

    /**
     * @brief Select monitors from the solver file, replacing any earlier selection.
     * @param[in] monitors Variables by class and bus number or device ID.
     * @param[in,out] model Parsed case data.
     * @return Whether any bus or device has selected variables.
     */
    bool applyMonitors(const MonitorSelection& monitors, SystemModelData<>& model)
    {
      const std::vector<std::string> empty;

      const auto names = [&monitors, &empty](const std::string& kind,
                                             const std::string& id) -> const auto&
      {
        const auto group = monitors.find(kind);
        if (group == monitors.end())
        {
          return empty;
        }
        const auto& selection = group->second;
        const auto  it        = selection.find(selection.contains(id) ? id : "*");
        return it == selection.end() ? empty : it->second;
      };

      bool selected = false;
      for (auto& bus : model.bus)
      {
        bus.monitored_variables.clear();
        for (const auto& name : names("Bus", std::to_string(bus.bus_id)))
        {
          const auto key = Utilities::enum_cast<BusMonitorableVariables>(name);
          if (!key)
          {
            throw std::invalid_argument(std::format("Unknown Bus monitor '{}'", name));
          }
          bus.monitored_variables.insert(*key);
          selected = true;
        }
      }
      const auto& registry = ComponentRegistry<double, size_t>::instance();
      for (auto& device : model.device)
      {
        const auto& entry = registry.at(device.device_class);
        device.monitored_variables.clear();
        for (const auto& name : names(device.device_class, device.disambiguation_string))
        {
          if (!entry.monitors.contains(name))
          {
            throw std::invalid_argument(
                std::format("Unknown {} monitor '{}'", device.device_class, name));
          }
          device.monitored_variables.insert(name);
          selected = true;
        }
      }
      return selected;
    }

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

    void applyState(std::istream& stream, SystemModelData<double, size_t>& data)
    {
      applyState(json::parse(stream), data);
    }

    void applyState(const std::filesystem::path& file, SystemModelData<double, size_t>& data)
    {
      std::ifstream stream(file);
      if (!stream)
      {
        throw std::runtime_error("Could not open file " + file.string());
      }
      applyState(stream, data);
    }
  } // namespace EMT
} // namespace GridKit
