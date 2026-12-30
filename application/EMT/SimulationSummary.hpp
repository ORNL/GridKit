/**
 * @file SimulationSummary.hpp
 * @brief End-of-run reductions for the distributed EMT application.
 */
#pragma once

#include <array>
#include <cstdint>

#if defined(__linux__)
#include <sys/resource.h>
#endif

#include <GridKit/Parallel/Exchange.hpp>
#include <GridKit/Solver/Dynamic/Ida.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit::EMT
{
  struct SimulationSummary
  {
    std::uint64_t pending;
    double        initialization;
    double        integration;

    /// Only rank zero uses the aggregate. No collectives are needed during integration.
    void reduce(MPI_Comm comm, int rank)
    {
      double memory = 0;
#if defined(__linux__)
      rusage usage{};
      if (getrusage(RUSAGE_SELF, &usage) == 0)
        memory = static_cast<double>(usage.ru_maxrss) / 1024.;
#endif
      std::uint64_t total{};
      MPI_Reduce(&pending, &total, 1, MPI_UINT64_T, MPI_SUM, 0, comm);
      const std::array      local{initialization, integration, memory};
      std::array<double, 3> peak{};
      MPI_Reduce(local.data(), peak.data(), static_cast<int>(peak.size()), MPI_DOUBLE, MPI_MAX, 0, comm);
      if (rank == 0)
      {
        pending        = total;
        initialization = peak[0];
        integration    = peak[1];
        Utilities::Logger::summary() << "Initialization took " << initialization << " seconds\n";
        if (peak[2] > 0)
          Utilities::Logger::summary() << "Peak rank memory " << peak[2] << " MiB\n";
      }
    }
  };
} // namespace GridKit::EMT
