/**
 * @file CurrentLimits.hpp
 * @brief Current limits shared by REECA and REECB.
 */

#pragma once

#include <cmath>
#include <limits>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Constants.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      /**
       * @brief Smooth current capacity remaining on the other axis.
       * @tparam real_type Type of the current rating.
       * @tparam value_type Scalar used to evaluate the equations.
       * @param[in] limit Total current limit on the converter base.
       * @param[in] high Priority current on the converter base.
       * @return Remaining current in per unit of the converter rating.
       */
      template <typename real_type, typename value_type>
      [[gnu::always_inline]] inline value_type currentCapacity(real_type limit, value_type high)
      {
        using RealT = real_type;

        constexpr RealT  width  = ONE<RealT> / Math::MU<RealT>;
        constexpr RealT  knee   = 100.0 * std::numeric_limits<RealT>::epsilon() * width;
        const value_type square = (limit - high) * (limit + high);

        // Scale the norm before squaring. Use the conjugate when the circle is exceeded.
        const value_type magnitude = std::abs(square);
        const value_type scale     = magnitude + knee;
        const value_type x         = magnitude / scale;
        const value_type y         = knee / scale;
        const value_type half_sum  = HALF<RealT> * magnitude + HALF<RealT> * scale * std::sqrt(x * x + y * y);
        const value_type hinge     = HALF<RealT> * square + HALF<RealT> * magnitude + QUARTER<RealT> * knee * (knee / half_sum);
        return hinge / std::sqrt(hinge + width * width);
      }

      /// A negative trial limit closes the interval without changing the dependency pattern.
      template <typename value_type>
      [[gnu::always_inline]] inline value_type nonnegativeLimit(value_type limit)
      {
        return limit > 0.0 ? limit : 0.0 * limit;
      }
    } // namespace Controller
  } // namespace Model
} // namespace GridKit
