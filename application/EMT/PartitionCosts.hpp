/**
 * @file PartitionCosts.hpp
 * @brief Read placement weights for one physical part.
 */
#pragma once

#include <limits>

#include <nlohmann/json.hpp>

#include <GridKit/Parallel/Balance.hpp>

namespace GridKit::EMT
{
  inline Parallel::Cost measuredCost(const nlohmann::json& cost, int rank = -1)
  {
    return {cost.at("fill").get<double>(), cost.at("bytes").get<double>(), cost.at("solve_seconds").get<double>(), rank};
  }

  inline Parallel::Cost partitionCost(const nlohmann::json& part)
  {
    int rank = -1;
    if (part.contains("rank"))
    {
      const auto& value = part.at("rank");
      if (!value.is_number_unsigned() || value > std::numeric_limits<int>::max())
        throw std::invalid_argument("Invalid partition rank");
      value.get_to(rank);
    }
    if (part.contains("cost"))
      return measuredCost(part.at("cost"), rank);
    if (rank >= 0 && !part.contains("buses") && !part.contains("devices"))
      return {1., 1., 1., rank};
    if (!part.at("buses").is_number_unsigned() || !part.at("devices").is_number_unsigned())
      throw std::invalid_argument("Invalid partition size");
    const double work = part.at("buses").get<double>() + part.at("devices").get<double>();
    return {work, work, work, rank};
  }
} // namespace GridKit::EMT
