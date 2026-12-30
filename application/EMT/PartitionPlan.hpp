/**
 * @file PartitionPlan.hpp
 * @brief Assign physical parts once and send each rank its input list.
 */
#pragma once

#include <fstream>
#include <map>
#include <set>
#include <vector>

#include <GridKit/Parallel/Balance.hpp>
#include <GridKit/Parallel/Exchange.hpp>

#include "AnalysisUtilities.hpp"

namespace GridKit::EMT
{
  // Exchange variable-length startup records only between participating ranks.
  // Every send is posted before this rank waits for its first incoming record.
  inline std::map<int, json> exchangeRecords(MPI_Comm comm, const std::map<int, json>& outgoing, const std::set<int>& sources)
  {
    constexpr int                     tag = 0;
    std::vector<MPI_Request>          requests;
    std::vector<std::vector<uint8_t>> buffers;
    for (const auto& [rank, records] : outgoing)
    {
      const auto& data = buffers.emplace_back(json::to_cbor(records));
      MPI_Isend(data.data(), Parallel::checkedIndex<int>(data.size()), MPI_BYTE, rank, tag, comm, &requests.emplace_back());
    }
    std::map<int, json> incoming;
    for (int rank : sources)
    {
      MPI_Status status;
      MPI_Probe(rank, tag, comm, &status);
      int count;
      MPI_Get_count(&status, MPI_BYTE, &count);
      std::vector<uint8_t> data(static_cast<size_t>(count));
      MPI_Recv(data.data(), count, MPI_BYTE, rank, tag, comm, MPI_STATUS_IGNORE);
      incoming.emplace(rank, json::from_cbor(data));
    }
    MPI_Waitall(Parallel::checkedIndex<int>(requests.size()), requests.data(), MPI_STATUSES_IGNORE);
    return incoming;
  }

  inline json assignPartitions(const fs::path& path, MPI_Comm comm, int rank, int size, std::vector<uint64_t>& shared)
  {
    if (rank)
    {
      auto incoming = exchangeRecords(comm, {}, {0});
      return std::move(incoming.at(0));
    }

    std::ifstream input(path);
    if (!input)
      throw std::runtime_error("Cannot open " + path.string());
    const auto                  plan  = json::parse(input);
    const auto&                 parts = plan.at("partitions");
    std::vector<Parallel::Cost> costs;
    for (const auto& part : parts)
    {
      const auto pinned = part.value("rank", -1);
      if (part.contains("cost"))
      {
        const auto& cost = part.at("cost");
        costs.push_back({cost.at("fill").get<double>(), cost.at("bytes").get<double>(), cost.at("solve_seconds").get<double>(), pinned});
      }
      else
      {
        if (pinned < 0)
          throw std::invalid_argument("An unassigned part needs measured KLU costs");
        costs.push_back({1., 1., 1., pinned});
      }
    }
    const auto                      assigned = Parallel::balance(costs, size);
    std::map<int, json>             packets;
    std::map<size_t, int>           owners;
    std::map<size_t, std::set<int>> subscribers;
    for (size_t k = 0; k < parts.size(); ++k)
    {
      const auto  target = assigned[k];
      const auto& part   = parts[k];
      auto        ids    = part.at("interface_buses").get<std::vector<size_t>>();
      std::ranges::sort(ids);
      if (std::adjacent_find(ids.begin(), ids.end()) != ids.end())
        throw std::invalid_argument("Duplicate interface bus in partition");
      for (auto id : ids)
      {
        const auto owner = owners.try_emplace(id, target).first->second;
        if (subscribers[id].insert(target).second)
        {
          packets[target]["owners"].push_back({id, owner});
          if (owner != target)
            packets[owner]["send"].push_back({target, id});
        }
      }
      packets[target]["files"].push_back({{"system_model_file", part.at("system_model_file")}, {"state_file", part.at("state_file")}, {"interface_buses", std::move(ids)}});
    }
    for (const auto& [id, owner] : owners)
      shared.push_back(id);
    json local = std::move(packets.at(0));
    packets.erase(0);
    exchangeRecords(comm, packets, {});
    return local;
  }
} // namespace GridKit::EMT
