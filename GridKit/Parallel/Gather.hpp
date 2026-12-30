/**
 * @file Gather.hpp
 * @brief Reuse counts and displacements for a variable number of entries per rank.
 */
#pragma once

#include <cstdint>

#include <GridKit/Parallel/Exchange.hpp>

namespace GridKit::Parallel
{
  class Gather
  {
  public:
    void configure(MPI_Comm comm, size_t local)
    {
      comm_    = comm;
      int size = 0;
      MPI_Comm_size(comm, &size);
      MPI_Comm_rank(comm, &rank_);
      const uint64_t        length = local;
      std::vector<uint64_t> lengths(rank_ == 0 ? static_cast<size_t>(size) : 0);
      MPI_Gather(&length, 1, MPI_UINT64_T, lengths.data(), 1, MPI_UINT64_T, 0, comm_);
      // Reject an overflowing count or displacement on every participant.
      int valid = 1;
      if (rank_ == 0)
      {
        counts_.resize(lengths.size());
        offsets_.resize(lengths.size());
        total_ = 0;
        for (size_t i = 0; i < lengths.size(); ++i)
        {
          if (lengths[i] > static_cast<size_t>(std::numeric_limits<int>::max()) - total_)
          {
            valid = 0;
            break;
          }
          offsets_[i]  = static_cast<int>(total_);
          counts_[i]   = static_cast<int>(lengths[i]);
          total_      += lengths[i];
        }
      }
      MPI_Bcast(&valid, 1, MPI_INT, 0, comm_);
      if (!valid)
      {
        throw std::overflow_error("Gather exceeds MPI count range");
      }
      local_ = static_cast<int>(local);
    }

    template <typename T>
    void collect(const std::vector<T>& local, std::vector<T>& all, MPI_Datatype type) const
    {
      if (rank_ == 0)
      {
        all.resize(total_);
      }
      MPI_Gatherv(local.data(), local_, type, all.data(), counts_.data(), offsets_.data(), type, 0, comm_);
    }

    void scatter(const std::vector<double>& all, std::vector<double>& local) const
    {
      MPI_Scatterv(all.data(), counts_.data(), offsets_.data(), MPI_DOUBLE, local.data(), local_, MPI_DOUBLE, 0, comm_);
    }

  private:
    MPI_Comm         comm_{MPI_COMM_NULL};
    int              rank_{}, local_{};
    size_t           total_{};
    std::vector<int> counts_, offsets_;
  };
} // namespace GridKit::Parallel
