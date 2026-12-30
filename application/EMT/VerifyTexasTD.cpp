/**
 * @file VerifyTexasTD.cpp
 * @brief Read converted files with the production EMT reader before distributing them.
 */
#include <algorithm>
#include <fstream>
#include <map>
#include <set>
#include <stdexcept>

#include <GridKit/Model/EMT/Bus/Bus.hpp>
#include <GridKit/Model/EMT/CaseReader.hpp>
#include <GridKit/Utilities/Parallel.hpp>

#include "PartitionCosts.hpp"
#include "TexasTD.hpp"

namespace GridKit::EMT::TexasTD
{
  void verify(const std::filesystem::path& path)
  {
    const auto  plan  = json::parse(std::ifstream(path));
    const auto& parts = plan.at("partitions");
    const auto  dir   = path.parent_path();
    // Verify the whole layout before any rank opens its local subset.
    if (!parts.is_array() || parts.size() < 2 || parts.front().at("rank") != 0)
    {
      throw std::invalid_argument("TexasTD needs transmission on rank zero and at least one feeder");
    }
    std::set<size_t>                primaries, connected;
    std::set<std::filesystem::path> files;
    for (size_t i = 0; i < parts.size(); ++i)
    {
      const auto& part = parts.at(i);
      if (i && part.contains("rank"))
        throw std::invalid_argument("TexasTD feeder placement is determined at launch");
      if (part.contains("cost") != parts.front().contains("cost"))
        throw std::invalid_argument("Incomplete partition cost profile");
      partitionCost(part).validate();
      for (const auto* key : {"system_model_file", "state_file"})
      {
        auto file = (dir / part.at(key).get<std::string>()).lexically_normal();
        if (!files.insert(file).second)
        {
          throw std::invalid_argument("Repeated TexasTD input " + file.string());
        }
      }
      const auto& buses = part.at("interface_buses");
      if (!buses.is_array() || buses.empty() || (i && buses.size() != 1))
      {
        throw std::invalid_argument("Invalid TexasTD interface in part " + std::to_string(i));
      }
      if (i == 0)
      {
        primaries = buses.get<std::set<size_t>>();
        if (primaries.size() != buses.size())
        {
          throw std::invalid_argument("Repeated transmission interface bus");
        }
      }
      else
      {
        connected.insert(buses.front().get<size_t>());
      }
    }
    if (primaries != connected)
    {
      throw std::invalid_argument("Transmission and feeder interfaces disagree");
    }

    using BusData = CaseReader::DataT::BusDataT;
    std::map<size_t, BusData> transmission;
    const auto                check = [&](size_t i)
    {
      const auto&              part = parts.at(i);
      CaseReader               reader(dir / part.at("system_model_file").get<std::string>(), dir / part.at("state_file").get<std::string>());
      auto                     group = reader.header();
      std::map<size_t, size_t> width;
      size_t                   devices = 0;
      while (reader.read(group))
      {
        for (const auto& bus : group.bus)
        {
          const auto& voltage = bus.initial_values.at(BusInitialValues::v);
          if (!width.emplace(bus.bus_id, voltage.values.size()).second)
          {
            throw std::invalid_argument("Duplicate bus in part " + std::to_string(i));
          }
          if (i == 0)
          {
            transmission.emplace(bus.bus_id, bus);
          }
          else if (bus.bus_id == part.at("interface_buses").at(0))
          {
            const auto&         original = std::as_const(transmission).at(bus.bus_id);
            Bus<double, size_t> local(bus), owner(original);
            if (local.baseVoltage() != owner.baseVoltage() || local.size() != owner.size() || !voltage.matches(original.initial_values.at(BusInitialValues::v)))
            {
              throw std::invalid_argument("Inconsistent shared bus " + std::to_string(bus.bus_id));
            }
          }
        }
        for (const auto& device : group.device)
        {
          for (const auto& [port, bus] : device.buses)
          {
            const auto n = width.at(bus.number);
            for (auto phase : bus.phases)
            {
              if (phase == 0 || phase > n)
              {
                throw std::invalid_argument("Invalid phase on " + device.label());
              }
            }
          }
        }
        devices += group.device.size();
      }
      for (const auto& id : part.at("interface_buses"))
      {
        if (!width.contains(id.get<size_t>()))
        {
          throw std::invalid_argument("Missing interface bus");
        }
      }
      if (devices != part.at("devices") || width.size() != part.at("buses"))
      {
        throw std::invalid_argument("Invalid counts in part " + std::to_string(i));
      }
    };
    check(0);
    Utilities::parallelFor(parts.size() - 1, 1, [&](size_t i)
                           { check(i + 1); });
    size_t buses = 0, devices = 0;
    for (const auto& part : parts)
    {
      buses   += part.at("buses").get<size_t>();
      devices += part.at("devices").get<size_t>();
    }
    if (buses - (parts.size() - 1) != plan.at("buses") || devices != plan.at("devices"))
    {
      throw std::invalid_argument("Inconsistent global counts");
    }
  }
} // namespace GridKit::EMT::TexasTD
