/**
 * @file Initialization.hpp
 * @brief Invert the smooth limiter when initializing controller states.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <limits>

#include <GridKit/CommonMath.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      /// Use a finite preimage one machine epsilon inside either limit.
      template <typename real_type>
      real_type inverseClamp(real_type output, real_type lower, real_type upper)
      {
        constexpr real_type mu      = Math::MU<real_type>;
        constexpr real_type epsilon = std::numeric_limits<real_type>::epsilon();

        const real_type above_lower = std::log(-std::expm1(-mu * std::max(output - lower, epsilon)));
        const real_type below_upper = std::log(-std::expm1(-mu * std::max(upper - output, epsilon)));
        return output + (above_lower - below_upper) / mu;
      }
    } // namespace Controller
  } // namespace Model
} // namespace GridKit
