/**
 * @file Parallel.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Loops over the threads of OpenMP, serial without it.
 */

#pragma once

#include <algorithm>
#include <cstddef>
#include <exception>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace GridKit
{
  namespace Utilities
  {
    /// Entries of a block of a vector, which stays in the cache of a core
    inline constexpr std::size_t BLOCK_SIZE = 1024;

    /// Entries for which starting the threads takes longer than the loop
    inline constexpr std::size_t SERIAL_SIZE = 4096;

    inline bool useThreads()
    {
#ifdef _OPENMP
      return !omp_in_parallel() && omp_get_max_threads() > 1;
#else
      return false;
#endif
    }

    /// Target several batches per worker. Long jobs run alone, while small
    /// consecutive jobs share the cost of one dynamic scheduling decision.
    template <typename Cost>
    std::vector<size_t> batches(size_t size, const Cost& cost)
    {
      std::vector<size_t> first{0};
      size_t              workers = 1;
#ifdef _OPENMP
      if (useThreads())
      {
        workers = static_cast<size_t>(omp_get_max_threads());
      }
#endif
      double total = 0;
      for (size_t k = 0; k < size; ++k)
      {
        total += cost(k);
      }
      const auto target = total / static_cast<double>(4 * workers);
      double     work   = 0;
      for (size_t k = 0; k < size; ++k)
      {
        if (k != first.back() && work + cost(k) > target)
        {
          first.push_back(k);
          work = 0;
        }
        work += cost(k);
      }
      if (size)
      {
        first.push_back(size);
      }
      return first;
    }

    /// Assign contiguous, similarly sized jobs to the same workers across calls.
    template <typename BodyT>
    void staticFor(std::size_t size, const BodyT& body)
    {
      if (size < 2 || !useThreads())
      {
        for (std::size_t k = 0; k < size; ++k)
        {
          body(k);
        }
        return;
      }
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
      for (std::size_t k = 0; k < size; ++k)
      {
        body(k);
      }
    }

    /**
     * @brief Call `body(first, last)` for each block of `size` entries.
     *
     * Each thread takes the same blocks in every loop of a size. A short vector is one block.
     *
     * @param[in] size Number of entries.
     * @param[in] body Function of the first entry and of the end of a block. It must not throw.
     */
    template <typename BodyT>
    void forEachBlock(std::size_t size, const BodyT& body)
    {
      // A parallel region takes time even with one thread
      if (size <= SERIAL_SIZE || !useThreads())
      {
        body(0, size);
        return;
      }

      const std::size_t blocks = (size + BLOCK_SIZE - 1) / BLOCK_SIZE;
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
      for (std::size_t block = 0; block < blocks; ++block)
      {
        const std::size_t first = block * BLOCK_SIZE;
        body(first, std::min(size, first + BLOCK_SIZE));
      }
    }

    /**
     * @brief Call `body(k)` for each `k` below `size`, in an order that differs between calls.
     *
     * @param[in] size Number of calls.
     * @param[in] grain Number of consecutive calls that a thread takes. A loop of no more calls is serial.
     * @param[in] body Function of `k`.
     *
     * @throws The exception of the smallest `k` that throws, after the loop.
     */
    template <typename BodyT>
    void parallelFor(std::size_t size, std::size_t grain, const BodyT& body)
    {
      if (size <= grain || !useThreads())
      {
        for (std::size_t k = 0; k < size; ++k)
        {
          body(k);
        }
        return;
      }

      std::exception_ptr error;
      std::size_t        failed = size;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, grain)
#endif
      for (std::size_t k = 0; k < size; ++k)
      {
        try
        {
          body(k);
        }
        catch (...)
        {
#ifdef _OPENMP
#pragma omp critical(gridkit_parallel_for)
#endif
          if (k < failed)
          {
            failed = k;
            error  = std::current_exception();
          }
        }
      }
      if (error)
      {
        std::rethrow_exception(error);
      }
    }
  } // namespace Utilities
} // namespace GridKit
