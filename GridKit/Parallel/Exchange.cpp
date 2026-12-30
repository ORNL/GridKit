/**
 * @file Exchange.cpp
 * @brief Exchange only the entries on inter-rank connections.
 */
#include "Exchange.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <set>

namespace GridKit::Parallel
{
  Exchange::Exchange(MPI_Comm comm, const std::vector<Bus>& buses)
    : comm_(comm)
  {
    int rank = 0, size = 0;
    MPI_Comm_rank(comm_, &rank);
    MPI_Comm_size(comm_, &size);
    if (size < 2)
    {
      throw std::invalid_argument("Distributed EMT needs at least two MPI ranks");
    }

    std::map<size_t, Bus> local;
    std::vector<uint64_t> entries;
    for (const auto& bus : buses)
    {
      if (!local.emplace(bus.number, bus).second || !bus.width || bus.owner < 0 || bus.owner >= size)
      {
        throw std::invalid_argument("Invalid interface bus");
      }
      if (bus.owner != rank)
      {
        ghosts_ += bus.width;
      }
      entries.insert(entries.end(), {bus.number, bus.width, static_cast<uint64_t>(bus.owner)});
    }
    std::vector<int> counts(static_cast<size_t>(size)), offsets(static_cast<size_t>(size));
    const auto       count = checkedIndex<int>(entries.size());
    MPI_Allgather(&count, 1, MPI_INT, counts.data(), 1, MPI_INT, comm_);
    size_t total = 0;
    for (size_t i = 0; i < counts.size(); ++i)
    {
      offsets[i]  = checkedIndex<int>(total);
      total      += static_cast<size_t>(counts[i]);
    }
    checkedIndex<int>(total);
    std::vector<uint64_t> all(total);
    MPI_Allgatherv(entries.data(), count, MPI_UINT64_T, all.data(), counts.data(), offsets.data(), MPI_UINT64_T, comm_);

    struct Shared
    {
      size_t        width;
      int           owner;
      std::set<int> ranks;
    };

    has_ghosts_.resize(counts.size());
    std::map<size_t, Shared> shared;
    for (size_t r = 0; r < counts.size(); ++r)
    {
      for (int i = 0; i < counts[r]; i += 3)
      {
        const auto k     = static_cast<size_t>(offsets[r]) + static_cast<size_t>(i);
        const auto owner = checkedIndex<int>(all[k + 2]);
        auto&      item  = shared.try_emplace(all[k], Shared{all[k + 1], owner, {}}).first->second;
        if (item.owner != owner || item.width != all[k + 1])
        {
          throw std::invalid_argument("Inconsistent interface ownership or width");
        }
        item.ranks.insert(static_cast<int>(r));
        if (owner != static_cast<int>(r))
        {
          has_ghosts_[r] = true;
        }
      }
    }
    for (const auto& [id, item] : shared)
    {
      if (!item.ranks.contains(item.owner))
      {
        throw std::invalid_argument("Missing interface owner");
      }
      if (item.ranks.contains(rank))
      {
        const auto& bus = local.at(id);
        for (size_t k = 0; k < item.width; ++k)
        {
          const auto index = bus.offset + k;
          if ((index < ghosts_) != (item.owner != rank) || !interface_.emplace(index, global_size_ + k).second)
          {
            throw std::invalid_argument("Ghost interface buses must precede owned buses");
          }
          if (item.owner != rank)
          {
            peers_[item.owner].receive.push_back(index);
          }
          else
          {
            for (int peer : item.ranks)
            {
              if (peer != rank)
              {
                peers_[peer].send.push_back(index - ghosts_);
              }
            }
          }
        }
      }
      global_size_ += item.width;
    }
    checkedIndex<int>(4 * global_size_ + 1);
    for (auto& [peer, data] : peers_)
    {
      data.outgoing.resize(2 * data.send.size());
      data.incoming.resize(2 * data.receive.size());
    }
    requests_.reserve(2 * peers_.size());
    y_ghost.resize(ghosts_);
    yp_ghost.resize(ghosts_);
    f_ghost.resize(ghosts_);
    root_counts_.resize(static_cast<size_t>(size));
    root_offsets_.resize(static_cast<size_t>(size));
  }

  void Exchange::post(bool reverse, int width)
  {
    requests_.clear();
    for (auto& [rank, p] : peers_)
    {
      auto& buffer = reverse ? p.outgoing : p.incoming;
      if (!buffer.empty())
      {
        MPI_Irecv(buffer.data(), checkedIndex<int>(buffer.size() / 2 * static_cast<size_t>(width)), MPI_DOUBLE, rank, 1, comm_, &requests_.emplace_back());
      }
    }
    for (auto& [rank, p] : peers_)
    {
      auto& buffer = reverse ? p.incoming : p.outgoing;
      if (!buffer.empty())
      {
        MPI_Isend(buffer.data(), checkedIndex<int>(buffer.size() / 2 * static_cast<size_t>(width)), MPI_DOUBLE, rank, 1, comm_, &requests_.emplace_back());
      }
    }
  }

  void Exchange::wait()
  {
    MPI_Waitall(checkedIndex<int>(requests_.size()), requests_.data(), MPI_STATUSES_IGNORE);
  }

  void Exchange::gather(const double* y, const double* yp)
  {
    beginGather(y, yp);
    finishGather();
  }

  void Exchange::beginGather(const double* y, const double* yp)
  {
    gathering_rates_ = yp != nullptr;
    for (auto& [rank, p] : peers_)
    {
      size_t k = 0;
      for (auto i : p.send)
      {
        p.outgoing[k++] = y[i];
        if (yp)
        {
          p.outgoing[k++] = yp[i];
        }
      }
    }
    post(false, gathering_rates_ ? 2 : 1);
  }

  void Exchange::finishGather()
  {
    wait();
    for (auto& [rank, p] : peers_)
    {
      size_t k = 0;
      for (auto i : p.receive)
      {
        y_ghost[i] = p.incoming[k++];
        if (gathering_rates_)
        {
          yp_ghost[i] = p.incoming[k++];
        }
      }
    }
  }

  int Exchange::sum(double* owned, std::optional<int> status)
  {
    int         local = status.value_or(0);
    int         result[2]{std::min(0, local), -std::max(0, local)};
    MPI_Request request = MPI_REQUEST_NULL;
    if (status)
    {
      MPI_Iallreduce(MPI_IN_PLACE, result, 2, MPI_INT, MPI_MIN, comm_, &request);
    }
    for (auto& [rank, p] : peers_)
    {
      for (size_t k = 0; k < p.receive.size(); ++k)
      {
        p.incoming[k] = local ? 0 : f_ghost[p.receive[k]];
      }
    }
    post(true, 1);
    wait();
    if (status)
    {
      MPI_Wait(&request, MPI_STATUS_IGNORE);
      if (result[0] || result[1])
      {
        return result[0] ? result[0] : -result[1];
      }
    }
    for (auto& [rank, p] : peers_)
    {
      for (size_t k = 0; k < p.send.size(); ++k)
      {
        owned[p.send[k]] += p.outgoing[k];
      }
    }
    return 0;
  }

  void Exchange::update(double* y, double* yp)
  {
    gather(y + ghosts_, yp + ghosts_);
    std::copy(y_ghost.begin(), y_ghost.end(), y);
    std::copy(yp_ghost.begin(), yp_ghost.end(), yp);
  }

  void Exchange::tags(std::vector<bool>& differential)
  {
    std::vector<int> tags(global_size_);
    for (auto [local, global] : interface_)
    {
      tags[global] = differential[local];
    }
    MPI_Allreduce(MPI_IN_PLACE, tags.data(), checkedIndex<int>(tags.size()), MPI_INT, MPI_MAX, comm_);
    for (auto [local, global] : interface_)
    {
      differential[local] = tags[global] != 0;
    }
  }

  void Exchange::initial(const double* y, const double* yp, double* f, double* scale, double* rate, std::vector<bool>& constrained)
  {
    gather(y + ghosts_, yp + ghosts_);
    bool mismatch = false;
    for (size_t i = 0; i < ghosts_; ++i)
    {
      mismatch |= y[i] != y_ghost[i] || yp[i] != yp_ghost[i];
    }
    // Include the mismatch flag in the same collective as the initial rows.
    std::vector<double> sums(4 * global_size_ + 1);
    sums.back() = mismatch;
    for (auto [local, global] : interface_)
    {
      sums[4 * global]     = f[local];
      sums[4 * global + 1] = scale[local];
      sums[4 * global + 2] = rate[local];
      sums[4 * global + 3] = !constrained[local];
    }
    MPI_Allreduce(MPI_IN_PLACE, sums.data(), checkedIndex<int>(sums.size()), MPI_DOUBLE, MPI_SUM, comm_);
    if (sums.back() != 0)
    {
      throw std::invalid_argument("Inconsistent initial interface voltage");
    }
    for (auto [local, global] : interface_)
    {
      f[local]           = sums[4 * global];
      scale[local]       = sums[4 * global + 1];
      rate[local]        = sums[4 * global + 2];
      constrained[local] = sums[4 * global + 3] == 0;
    }
  }

  int Exchange::status(int local) const
  {
    int result[2]{std::min(0, local), -std::max(0, local)};
    MPI_Allreduce(MPI_IN_PLACE, result, 2, MPI_INT, MPI_MIN, comm_);
    return result[0] ? result[0] : -result[1];
  }

  bool Exchange::any(bool local) const
  {
    int value = local;
    MPI_Allreduce(MPI_IN_PLACE, &value, 1, MPI_INT, MPI_MAX, comm_);
    return value != 0;
  }

  double Exchange::minimum(double value) const
  {
    MPI_Allreduce(MPI_IN_PLACE, &value, 1, MPI_DOUBLE, MPI_MIN, comm_);
    return value;
  }

  int Exchange::setRoots(size_t local)
  {
    int rank = 0;
    MPI_Comm_rank(comm_, &rank);
    const auto count = checkedIndex<int>(local);
    MPI_Allgather(&count, 1, MPI_INT, root_counts_.data(), 1, MPI_INT, comm_);
    roots_       = 0;
    root_owner_  = -1;
    root_ghosts_ = false;
    for (size_t i = 0; i < root_counts_.size(); ++i)
    {
      if (root_counts_[i])
      {
        root_ghosts_ = root_ghosts_ || has_ghosts_[i];
        root_owner_  = roots_ == 0 ? static_cast<int>(i) : -1;
      }
      root_offsets_[i] = roots_;
      roots_           = checkedIndex<int>(static_cast<size_t>(roots_) + static_cast<size_t>(root_counts_[i]));
    }
    first_root_ = root_offsets_[static_cast<size_t>(rank)];
    return roots_;
  }

  void Exchange::collectRoots(double* roots) const
  {
    if (root_owner_ >= 0)
    {
      MPI_Bcast(roots, roots_, MPI_DOUBLE, root_owner_, comm_);
    }
    else if (roots_)
    {
      MPI_Allgatherv(MPI_IN_PLACE, 0, MPI_DOUBLE, roots, root_counts_.data(), root_offsets_.data(), MPI_DOUBLE, comm_);
    }
  }
} // namespace GridKit::Parallel
