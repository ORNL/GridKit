/**
 * @file Balance.hpp
 * @brief Assign physical parts by estimated or measured work and storage.
 */
#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>
#include <stdexcept>
#include <tuple>
#include <vector>

namespace GridKit::Parallel
{
  struct Cost
  {
    double fill, bytes, solve_seconds;
    int    rank{-1};

    void validate() const
    {
      // A pinned part entirely in the Schur border has no local KLU block.
      if (rank >= 0 && fill == 0 && bytes == 0 && solve_seconds == 0)
        return;
      for (double value : {fill, bytes, solve_seconds})
        if (!std::isfinite(value) || value <= 0)
          throw std::invalid_argument("Partition costs must be positive and finite");
    }
  };

  /// Place large parts first. Minimize the largest normalized load of a rank.
  inline std::vector<int> balance(const std::vector<Cost>& parts, int ranks)
  {
    if (ranks < 1 || parts.size() < static_cast<size_t>(ranks))
    {
      throw std::invalid_argument("Need at least one physical part per rank");
    }
    using Load = std::array<double, 3>;

    struct Rank
    {
      Load load{};
      bool occupied{false};
    };

    Load              total{};
    std::vector<Rank> loads(static_cast<size_t>(ranks));
    std::vector<Load> work;
    std::vector<int>  result;
    for (const auto& part : parts)
    {
      if (part.rank < -1 || part.rank >= ranks)
      {
        throw std::invalid_argument("Invalid partition rank");
      }
      result.push_back(part.rank);
      work.push_back({part.fill, part.bytes, part.solve_seconds});
      part.validate();
      for (size_t j = 0; j < 3; ++j)
      {
        total[j] += work.back()[j];
        if (!std::isfinite(total[j]))
        {
          throw std::overflow_error("Partition cost total exceeds double range");
        }
      }
    }
    for (auto& cost : work)
    {
      for (size_t j = 0; j < 3; ++j)
      {
        if (total[j] > 0)
          cost[j] /= total[j];
      }
    }
    const auto add = [](Load a, const Load& b)
    {
      for (size_t j = 0; j < 3; ++j)
      {
        a[j] += b[j];
      }
      return a;
    };
    std::vector<size_t> order;
    for (size_t i = 0; i < parts.size(); ++i)
    {
      if (result[i] < 0)
      {
        order.push_back(i);
      }
      else
      {
        auto& rank = loads[static_cast<size_t>(result[i])];
        rank       = {add(rank.load, work[i]), true};
      }
    }
    std::ranges::stable_sort(order, std::greater{}, [&](size_t i)
                             { return std::ranges::max(work[i]); });
    auto empty = loads.begin();
    for (size_t i : order)
    {
      empty                 = std::ranges::find_if_not(empty, loads.end(), &Rank::occupied);
      const auto placedLoad = [&](const Rank& rank)
      {
        const auto placed = add(rank.load, work[i]);
        return std::tuple{std::ranges::max(placed), std::accumulate(placed.begin(), placed.end(), 0.)};
      };
      auto selected = empty != loads.end() ? empty : std::ranges::min_element(loads, std::less{}, placedLoad);
      result[i]     = static_cast<int>(selected - loads.begin());
      *selected     = {add(selected->load, work[i]), true};
    }
    if (!std::ranges::all_of(loads, &Rank::occupied))
    {
      throw std::invalid_argument("Every rank must own a partition");
    }
    return result;
  }
} // namespace GridKit::Parallel
