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
    double        input, allocation, setup, consistent_ic;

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
      const std::array                 local{initialization, integration, memory, input, allocation, setup, consistent_ic};
      std::array<double, local.size()> peak{};
      MPI_Reduce(local.data(), peak.data(), static_cast<int>(peak.size()), MPI_DOUBLE, MPI_MAX, 0, comm);
      if (rank == 0)
      {
        pending        = total;
        initialization = peak[0];
        integration    = peak[1];
        Utilities::Logger::summary() << "Initialization took " << initialization << " seconds\n";
        Utilities::Logger::summary() << "Maximum rank seconds for input and model construction " << peak[3]
                                     << ", allocation " << peak[4] << ", solver setup " << peak[5]
                                     << ", IDACalcIC " << peak[6] << '\n';
        if (peak[2] > 0)
          Utilities::Logger::summary() << "Peak rank memory " << peak[2] << " MiB\n";
      }
    }
  };

#ifdef GRIDKIT_ENABLE_SUNDIALS_SPARSE
  /// Independent stage maxima need not be on the same rank.
  inline void reportKlu(MPI_Comm comm, int rank, const AnalysisManager::Sundials::Ida<double, size_t>& ida)
  {
    const auto                         stats = ida.blockStats();
    const std::array<std::uint64_t, 3> counts{stats.factors, stats.reused, stats.group_reuses};
    std::array<std::uint64_t, 3>       totals{};
    MPI_Reduce(counts.data(), totals.data(), static_cast<int>(counts.size()), MPI_UINT64_T, MPI_SUM, 0, comm);
    const std::array                  stages{ida.jacobianSeconds(), stats.elimination, stats.local_solve, stats.assembly, stats.factor, stats.solve, stats.communication};
    std::array<double, stages.size()> peak{};
    MPI_Reduce(stages.data(), peak.data(), static_cast<int>(stages.size()), MPI_DOUBLE, MPI_MAX, 0, comm);
    if (rank == 0)
    {
      const auto& [jacobian, elimination, local_solve, assembly, factor, solve, communication] = peak;
      Utilities::Logger::summary() << "KLU part factors " << totals[0] << ", exact reuses " << totals[1] << ", unchanged Schur groups " << totals[2] << '\n';
      Utilities::Logger::summary() << "Maximum rank seconds for Jacobian assembly " << jacobian
                                   << ", local elimination " << elimination << ", local solve " << local_solve << ", Schur assembly " << assembly
                                   << ", leader factor " << factor << ", leader solve " << solve
                                   << ", Schur communication " << communication << '\n';
    }
  }
#endif
} // namespace GridKit::EMT
