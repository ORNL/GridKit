#pragma once

#include <cmath>
#include <numbers>
#include <tuple>
#include <utility>

#include <GridKit/CommonMath.hpp>

namespace GridKit::PhasorDynamics
{
  /// Fit E S(E) = SB qramp(E - SA) through the two saturation points.
  /// A disabled curve returns zero coefficients.
  template <typename RealT>
  std::pair<RealT, RealT> saturationCoefficients(RealT E1, RealT SE1, RealT E2, RealT SE2)
  {
    RealT SA{0};
    RealT SB{0};
    if (SE1 == ZERO<RealT> && E2 != E1)
    {
      SA = E1;
      SB = SE2 * E2 / ((E2 - E1) * (E2 - E1));
    }
    else if (SE2 == ZERO<RealT> && E2 != E1)
    {
      SA = E2;
      SB = SE1 * E1 / ((E2 - E1) * (E2 - E1));
    }
    else if (SE1 * E1 > ZERO<RealT> && SE2 * E2 > ZERO<RealT> && SE1 * E1 != SE2 * E2)
    {
      const RealT ratio = std::sqrt(SE2 * E2 / (SE1 * E1));
      SA                = (ratio * E1 - E2) / (ratio - ONE<RealT>);
      SB                = SE1 * E1 / ((E1 - SA) * (E1 - SA));
    }
    return {SA, SB};
  }

  /// Limit a derivative at its lower bound.
  template <typename ScalarT, typename RealT = typename ScalarTraits<ScalarT>::RealT>
  __attribute__((always_inline)) inline ScalarT awmin(ScalarT x, ScalarT f, RealT xmin)
  {
    const ScalarT above = Math::above(x, xmin);
    return (above + (ONE<RealT> - above) * Math::sigmoid(f)) * f;
  }

  /// Anti-windup with lower and upper limits that vary with the state.
  template <typename ScalarT, typename RealT = typename ScalarTraits<ScalarT>::RealT>
  __attribute__((always_inline)) inline ScalarT awmoving(ScalarT x, ScalarT f, ScalarT lower, ScalarT upper)
  {
    const ScalarT above = Math::above(x - lower, ZERO<RealT>);
    const ScalarT below = Math::below(x - upper, ZERO<RealT>);
    return (above * below + (ONE<RealT> - below) * Math::sigmoid(-f) + (ONE<RealT> - above) * Math::sigmoid(f)) * f;
  }

  /// Limit the field derivative by exciter voltage below and field voltage above.
  template <typename ScalarT, typename RealT = typename ScalarTraits<ScalarT>::RealT>
  __attribute__((always_inline)) inline ScalarT awfe(ScalarT ve, ScalarT vfe, ScalarT f, RealT vemin, RealT vfemax)
  {
    const ScalarT above = Math::above(ve, vemin);
    const ScalarT below = Math::below(vfe, vfemax);
    return (above * below + (ONE<RealT> - below) * Math::sigmoid(-f) + (ONE<RealT> - above) * Math::sigmoid(f)) * f;
  }

  /// Anti-windup at the sharper transition used by limiter models.
  template <typename ScalarT, typename RealT = typename ScalarTraits<ScalarT>::RealT>
  __attribute__((always_inline)) inline ScalarT sharpAntiwindup(ScalarT x, ScalarT f, RealT lower, RealT upper)
  {
    const RealT   sharp = static_cast<RealT>(15.0);
    const ScalarT xs    = sharp * x;
    const ScalarT fs    = sharp * f;
    return Math::antiwindup(xs, fs, sharp * lower, sharp * upper) / sharp;
  }

  /// Smooth clamp at the transition used by limiter models.
  template <typename ScalarT, typename RealT = typename ScalarTraits<ScalarT>::RealT>
  __attribute__((always_inline)) inline ScalarT sharpClamp(ScalarT x, RealT lower, RealT upper)
  {
    const RealT   sharp = static_cast<RealT>(15.0);
    const ScalarT xs    = sharp * x;
    return Math::clamp(xs, sharp * lower, sharp * upper) / sharp;
  }

  /// Regularize the square root as the current margin approaches zero.
  template <typename ScalarT, typename RealT = typename ScalarTraits<ScalarT>::RealT>
  __attribute__((always_inline)) inline ScalarT sqrtramp(ScalarT x)
  {
    const RealT   width  = ONE<RealT> / Math::MU<RealT>;
    const RealT   knee   = static_cast<RealT>(1.0e-6);
    const ScalarT hinged = HALF<RealT> * (x + std::sqrt(x * x + knee * knee));
    return hinged / std::sqrt(hinged + width * width);
  }

  /// Apply a rate limit in the direction of increasing magnitude.
  template <typename ScalarT, typename RealT = typename ScalarTraits<ScalarT>::RealT>
  __attribute__((always_inline)) inline ScalarT rrpwr(ScalarT x, ScalarT f, RealT rate)
  {
    const ScalarT t     = std::tanh(HALF<RealT> * Math::MU<RealT> * x);
    const ScalarT abs_t = std::abs(t);
    const ScalarT w_pos = HALF<RealT> * t * (t + abs_t);
    const ScalarT w_neg = HALF<RealT> * t * (t - abs_t);
    return f + (ONE<RealT> - w_pos) * Math::ramp(-f - rate) - (ONE<RealT> - w_neg) * Math::ramp(f - rate);
  }

  /// Blend the up and down droop gains across zero frequency error.
  template <typename ScalarT, typename RealT = typename ScalarTraits<ScalarT>::RealT>
  __attribute__((always_inline)) inline ScalarT droop(ScalarT error, RealT down, RealT up)
  {
    return error * (down + (up - down) * Math::sigmoid(error));
  }

  /// Three operating regions of the exciter rectifier regulation curve.
  template <typename ScalarT, typename RealT = typename ScalarTraits<ScalarT>::RealT>
  __attribute__((always_inline)) inline ScalarT rectifier(ScalarT in)
  {
    const RealT   sqrt3 = std::numbers::sqrt3_v<RealT>;
    const RealT   in1   = static_cast<RealT>(0.25) * sqrt3;
    const RealT   in2   = static_cast<RealT>(0.75);
    const ScalarT mode1 = Math::clamp(in, ZERO<RealT>, in1);
    const ScalarT mode2 = Math::clamp(in, in1, in2);
    const ScalarT mode3 = Math::clamp(in, in2, ONE<RealT>);
    return ONE<RealT> - mode1 / sqrt3 + std::sqrt(in2 - mode2 * mode2) - in2 - sqrt3 * (mode3 - in2);
  }

  /// Choose a steady integrator input outside the smooth clamp transition.
  template <typename RealT>
  RealT restingIntegral(RealT value, RealT lower, RealT upper)
  {
    const RealT closed = static_cast<RealT>(36.0) / Math::MU<RealT>;
    if (value <= lower)
    {
      return lower - closed;
    }
    if (value >= upper)
    {
      return upper + closed;
    }
    return value;
  }
} // namespace GridKit::PhasorDynamics
