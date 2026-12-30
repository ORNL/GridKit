/**
 * @file Partitions.hpp
 * @brief Read only the physical parts assigned to this rank.
 */
#pragma once

#include <unordered_set>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/EMT/Bus/Bus.hpp>
#include <GridKit/Model/EMT/CaseReader.hpp>

#include "PartitionPlan.hpp"

namespace GridKit::EMT
{
  class Partitions
  {
    using Data = SystemModelData<>;

    struct File
    {
      fs::path            model, state;
      std::vector<size_t> buses;
    };

  public:
    Partitions(const fs::path& path, MPI_Comm comm, const MonitorSelection& monitors)
      : comm_(comm)
    {
      int size = 0;
      MPI_Comm_rank(comm_, &rank_);
      MPI_Comm_size(comm_, &size);
      if (size < 2)
      {
        throw std::invalid_argument("A partition file requires multiple MPI ranks");
      }
      std::vector<uint64_t> ids;
      auto                  plan  = assignPartitions(path, comm_, rank_, size, ids);
      // Also reject undeclared copies on ranks with no declared interest in a bus.
      int                   count = Parallel::checkedIndex<int>(ids.size());
      MPI_Bcast(&count, 1, MPI_INT, 0, comm_);
      ids.resize(static_cast<size_t>(count));
      MPI_Bcast(ids.data(), count, MPI_UINT64_T, 0, comm_);
      shared_ids_.insert(ids.begin(), ids.end());
      std::set<int> sources;
      for (const auto& entry : plan["owners"])
      {
        const auto owner = entry[1].get<int>();
        owners_.emplace(entry[0].get<size_t>(), owner);
        if (owner != rank_)
          sources.insert(owner);
      }

      // Only the first file owning a shared voltage needs a bus prepass.
      // Ghosts must be in the header before any private variables are numbered.
      std::map<size_t, Data::BusDataT> shared;
      for (const auto& entry : plan.at("files"))
      {
        const auto&      file = files_.emplace_back(path.parent_path() / entry.at("system_model_file").get<std::string>(),
                                               path.parent_path() / entry.at("state_file").get<std::string>(),
                                               entry.at("interface_buses").get<std::vector<size_t>>());
        std::set<size_t> needed;
        for (auto id : file.buses)
          if (owners_.at(id) == rank_ && !shared.contains(id))
            needed.insert(id);
        if (needed.empty() && files_.size() != 1)
          continue;
        auto reader = std::make_unique<CaseReader>(file.model, file.state);
        if (!needed.empty())
          for (auto& bus : reader->selectBuses(needed))
            if (!shared.emplace(bus.bus_id, std::move(bus)).second)
              throw std::invalid_argument("Repeated owned interface bus");
        if (files_.size() == 1)
        {
          header_ = reader->header();
          first_  = std::move(reader);
        }
      }

      std::map<int, json> outgoing;
      for (const auto& entry : plan["send"])
      {
        const auto& bus = shared.at(entry[1].get<size_t>());
        const auto& v   = bus.initial_values.at(BusInitialValues::v);
        const auto  kv  = Model::ParameterReader(bus, "Bus").readReal(BusParameters::base_voltage_kv).value_or(0.);
        outgoing[entry[0].get<int>()].push_back({bus.bus_id, kv, v.omega, v.values});
      }
      for (const auto& [owner, records] : exchangeRecords(comm_, outgoing, sources))
        for (const auto& record : records)
        {
          const auto id = record[0].get<size_t>();
          if (owners_.at(id) != owner || shared.contains(id))
            throw std::invalid_argument("Inconsistent interface owner");
          auto& bus                 = shared[id];
          bus.bus_id                = id;
          bus.device_class          = "Bus";
          bus.disambiguation_string = std::to_string(id);
          auto& v                   = bus.initial_values[BusInitialValues::v];
          record[2].get_to(v.omega);
          record[3].get_to(v.values);
          bus.parameters[BusParameters::num_phases]      = v.values.size();
          bus.parameters[BusParameters::base_voltage_kv] = record[1].get<double>();
        }
      double bases[] = {header_.freq_base, header_.va_base};
      MPI_Bcast(bases, 2, MPI_DOUBLE, 0, comm_);
      if (header_.freq_base != bases[0] || header_.va_base != bases[1])
      {
        throw std::invalid_argument("Inconsistent system bases across ranks");
      }
      for (bool remote : {true, false})
      {
        for (auto& [id, bus] : shared)
        {
          if ((owners_.at(id) != rank_) == remote)
          {
            interfaces_.emplace(id, header_.bus.size());
            header_.bus.push_back(std::move(bus));
          }
        }
      }
      applyMonitors(monitors, header_);
      for (auto& bus : header_.bus)
        if (owners_.at(bus.bus_id) != rank_)
          bus.monitored_variables.clear();
    }

    Data header() const
    {
      return header_;
    }

    template <typename Append>
    void read(SystemModel<double, size_t>& system, const Append& append)
    {
      Data group;
      for (const auto& file : files_)
      {
        auto       reader = first_ ? std::move(first_) : std::make_unique<CaseReader>(file.model, file.state);
        const auto bases  = reader->header();
        if (bases.freq_base != header_.freq_base || bases.va_base != header_.va_base)
          throw std::invalid_argument("Different system bases in partition files");

        size_t found = 0;
        while (reader->readBuses(group))
        {
          const auto isShared = [&](const auto& bus)
          {
            if (!shared_ids_.contains(bus.bus_id))
              return false;
            if (!std::ranges::binary_search(file.buses, bus.bus_id))
              throw std::invalid_argument("Undeclared shared bus");
            ++found;
            const auto&         original = header_.bus.at(interfaces_.at(bus.bus_id));
            const auto          voltage  = BusInitialValues::v;
            Bus<double, size_t> previous(original), current(bus);
            if (previous.size() != current.size() || previous.baseVoltage() != current.baseVoltage() || !original.initial_values.at(voltage).matches(bus.initial_values.at(voltage)))
              throw std::invalid_argument("Inconsistent shared bus");
            return true;
          };
          std::erase_if(group.bus, isShared);
          append(group);
        }
        if (found != file.buses.size())
          throw std::invalid_argument("Missing interface bus in local case");
        while (reader->read(group))
          append(group);
        // The header owns all shared variables. The remaining variables of
        // each file are consecutive, including those released during loading.
        ends_.try_emplace(system.size(), file.model);
        system.releaseBuses();
      }
      shared_ids_.clear();
      interfaces_.clear();
      header_ = {};
    }

    std::unique_ptr<Parallel::Exchange> connect(SystemModel<double, size_t>& system, const SolverData& data) const
    {
      std::vector<Parallel::Bus> buses;
      for (auto [id, owner] : owners_)
      {
        const auto& indices = system.getBus(id)->getVariableIndices();
        buses.push_back({id, indices.getData()[0], indices.getSize(), owner});
      }
      if (!data.event_labels.empty())
      {
        // The ordered device IDs come from the same solver file on every rank.
        std::vector<int> found;
        found.reserve(data.event_labels.size());
        for (const auto& [id, label] : data.event_labels)
        {
          found.push_back(!label.empty());
        }
        MPI_Allreduce(MPI_IN_PLACE, found.data(), Parallel::checkedIndex<int>(found.size()), MPI_INT, MPI_SUM, comm_);
        auto device = data.event_labels.begin();
        for (int count : found)
        {
          if (count != 1)
          {
            throw std::invalid_argument("Event device needs one owner: " + device->first);
          }
          ++device;
        }
      }
      auto exchange = std::make_unique<Parallel::Exchange>(comm_, buses);
      system.setExchange(*exchange);
      return exchange;
    }

    fs::path file(size_t first) const
    {
      auto it = ends_.upper_bound(first);
      if (it == ends_.end())
      {
        throw std::out_of_range("KLU part outside the local system");
      }
      return fs::absolute(it->second).lexically_normal();
    }

    void qualify(fs::path& path) const
    {
      if (!path.empty())
      {
        path = path.parent_path() / (path.stem().string() + ".rank" + std::to_string(rank_) + path.extension().string());
      }
    }

  private:
    MPI_Comm                    comm_;
    int                         rank_{};
    std::vector<File>           files_;
    std::map<size_t, int>       owners_;
    std::map<size_t, fs::path>  ends_;
    std::unordered_set<size_t>  shared_ids_;
    std::map<size_t, size_t>    interfaces_;
    std::unique_ptr<CaseReader> first_;
    Data                        header_;
  };
} // namespace GridKit::EMT
