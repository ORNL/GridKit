/**
 * @file ThreePhase.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Transforms of three-phase quantities to stationary and rotating coordinates.
 */

#pragma once

#include <array>
#include <cmath>
#include <numbers>

#include <GridKit/Constants.hpp>
#include <GridKit/ScalarTraits.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Projections of three-phase quantities on the d and q axes
    template <typename value_type>
    struct DQ
    {
      value_type d;
      value_type q;
    };

    /// Projections of three-phase quantities on the stationary alpha and beta axes
    template <typename value_type>
    struct AlphaBeta
    {
      value_type alpha;
      value_type beta;
    };

    /**
     * @brief alpha and beta projections of three-phase quantities.
     *
     * The transform keeps the amplitude of a balanced set, and the alpha axis
     * is the axis of phase a.
     *
     * @tparam value_type Scalar type of the kernel.
     * @param[in] abc Phases a, b and c.
     * @return The projections.
     */
    template <typename value_type>
    [[gnu::always_inline]] inline AlphaBeta<value_type> clarke(const value_type* abc)
    {
      using RealT = typename ScalarTraits<value_type>::RealT;

      return {(TWO<RealT> * abc[0] - abc[1] - abc[2]) / THREE<RealT>,
              (abc[1] - abc[2]) / std::numbers::sqrt3_v<RealT>};
    }

    /**
     * @brief d and q projections of three-phase quantities at angle `theta`.
     *
     * The transform keeps the amplitude of a balanced set, and q leads d by
     * pi/2.
     *
     * @tparam value_type Scalar type of the kernel.
     * @param[in] abc Phases a, b and c.
     * @param[in] theta Angle of the d axis from the axis of phase a [rad].
     * @return The projections.
     */
    template <typename value_type>
    [[gnu::always_inline]] inline DQ<value_type> park(const value_type* abc, value_type theta)
    {
      const auto       u = clarke(abc);
      const value_type c = std::cos(theta);
      const value_type s = std::sin(theta);
      return {u.alpha * c + u.beta * s, u.beta * c - u.alpha * s};
    }

    /**
     * @brief Phase values of a d-q vector with zero common mode.
     * @param[in] dq Projections along d and q, in that order.
     * @param[in] theta Angle of the d axis from the axis of phase a [rad].
     * @return Values of phases a, b and c.
     */
    template <typename value_type>
    [[gnu::always_inline]] inline std::array<value_type, 3> inversePark(const value_type* dq, value_type theta)
    {
      using RealT = typename ScalarTraits<value_type>::RealT;

      const value_type c     = std::cos(theta);
      const value_type s     = std::sin(theta);
      const value_type alpha = dq[0] * c - dq[1] * s;
      const value_type beta  = dq[0] * s + dq[1] * c;
      return {alpha,
              -(alpha - std::numbers::sqrt3_v<RealT> * beta) / TWO<RealT>,
              -(alpha + std::numbers::sqrt3_v<RealT> * beta) / TWO<RealT>};
    }
  } // namespace EMT
} // namespace GridKit
