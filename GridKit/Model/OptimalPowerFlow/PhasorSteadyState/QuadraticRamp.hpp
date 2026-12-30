/**
 * @file QuadraticRamp.hpp
 * @brief Quadratic ramp of the saturation functions.
 */

#pragma once

#include <cmath>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Constants.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace PhasorSteadyState
    {
      /**
       * @brief Quadratic ramp of CommonMath for a Hessian by Enzyme
       *
       * Written as a sum, so that the second derivative has a constant term,
       * which Enzyme sparsification needs. The `tanh` argument is bounded where
       * `tanh` is one, so that the second derivative is finite.
       *
       * @param[in] x - input signal
       * @return value of the quadratic ramp
       */
      template <typename scalar_type>
      [[gnu::always_inline]] inline scalar_type qramp(const scalar_type x)
      {
        using ScalarT = scalar_type;
        using RealT   = typename GridKit::ScalarTraits<ScalarT>::RealT;

        // Beyond this argument tanh is one in double precision.
        constexpr RealT TANH_SATURATED{20.0};

        const ScalarT argument = HALF<RealT> * Math::MU<RealT> * x;
        const ScalarT bounded  = HALF<RealT>
                                * (std::abs(argument + TANH_SATURATED)
                                   - std::abs(argument - TANH_SATURATED));
        const ScalarT half_square = HALF<RealT> * x * x;
        return half_square + half_square * std::tanh(bounded);
      }
    } // namespace PhasorSteadyState
  } // namespace OptimalPowerFlow
} // namespace GridKit
