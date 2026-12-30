/**
 * @file Exchange.hpp
 * @brief Distributed ownership of shared bus variables.
 */
#pragma once

#include <mpi.h>

#include <cstddef>
#include <limits>
#include <map>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

namespace GridKit::Parallel
{
  template <typename Int, typename Value>
  Int checkedIndex(Value value)
  {
    if (!std::in_range<Int>(value))
    {
      throw std::overflow_error("Index exceeds solver or message range");
    }
    return static_cast<Int>(value);
  }

  struct Bus
  {
    size_t number, offset, width;
    int    owner;
  };

  /// Ghost voltages precede the contiguous owned state on each rank.
  class Exchange
  {
  public:
    Exchange(MPI_Comm comm, const std::vector<Bus>& buses);

    MPI_Comm comm() const
    {
      return comm_;
    }

    size_t ghosts() const
    {
      return ghosts_;
    }

    size_t globalSize() const
    {
      return global_size_;
    }

    const std::map<size_t, size_t>& interface() const
    {
      return interface_;
    }

    /// Gather the owned voltage and its derivative, or a single matrix-vector input.
    void gather(const double* y, const double* yp = nullptr);
    /// Only local entries may be used between these calls. Finish before reusing the buffers.
    void beginGather(const double* y, const double* yp);
    void finishGather();
    /// Sum shared rows. If supplied, reduce the residual status concurrently.
    int  sum(double* owned, std::optional<int> status = std::nullopt);
    void update(double* y, double* yp);
    void initial(const double* y, const double* yp, double* f, double* scale, double* rate, std::vector<bool>& constrained);
    void tags(std::vector<bool>& differential);

    int    status(int local) const;
    bool   any(bool value) const;
    double minimum(double value) const;
    int    setRoots(size_t local);

    int numRoots() const
    {
      return roots_;
    }

    int firstRoot() const
    {
      return first_root_;
    }

    /// No voltage exchange is needed if all root owners have local state.
    bool rootsNeedGhosts() const
    {
      return root_ghosts_;
    }

    void collectRoots(double* roots) const;

    std::vector<double> y_ghost, yp_ghost, f_ghost;

  private:
    struct Peer
    {
      std::vector<size_t> send, receive;
      std::vector<double> outgoing, incoming;
    };

    void                     post(bool reverse, int width);
    void                     wait();
    bool                     gathering_rates_{};
    MPI_Comm                 comm_;
    std::map<int, Peer>      peers_;
    std::vector<MPI_Request> requests_;
    std::map<size_t, size_t> interface_;
    size_t                   ghosts_{}, global_size_{};
    std::vector<int>         root_counts_, root_offsets_;
    std::vector<bool>        has_ghosts_;
    int                      first_root_{}, roots_{}, root_owner_{-1};
    bool                     root_ghosts_{};
  };
} // namespace GridKit::Parallel
