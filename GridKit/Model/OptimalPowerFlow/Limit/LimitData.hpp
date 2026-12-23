/**
 * @file LimitData.hpp
 * @brief Modeling data for optimal power flow limits.
 */

#pragma once

#include <limits>
#include <string>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    /// Data of a `Limit`
    template <typename real_type>
    struct LimitData
    {
      std::string id;
      real_type   min{-std::numeric_limits<real_type>::infinity()}; ///< \f$h_\mathrm{min}\f$ Lower limit
      real_type   max{std::numeric_limits<real_type>::infinity()};  ///< \f$h_\mathrm{max}\f$ Upper limit
    };
  } // namespace OptimalPowerFlow
} // namespace GridKit
