#pragma once

#include <cassert>
#include <cmath>
#include <cstddef>
#include <optional>
#include <utility>

#include <GridKit/Constants.hpp>
#include <GridKit/ScalarTraits.hpp>

namespace GridKit
{
  namespace Math
  {
    /**
     * @brief Smoothing scale shared by CommonMath primitives
     *
     * Used by @ref sigmoid, @ref ramp, and functions composed from them to set
     * the width of smooth transitions.
     *
     * @tparam RealT - real data type
     */
    template <typename RealT>
    inline constexpr RealT MU = 240.0;

    /**
     * @brief Scaled sigmoid activation function
     *
     * @note The sigmoid constant (mu) value is chosen to balance accuracy
     * and finite derivatives. Large values more closely approximate a step
     * function, but can make the transition numerically stiff.
     *
     * @tparam ScalarT - scalar data type
     *
     * @param[in] x - expected to be of order 1
     * @return value of the sigmoid function
     */
    template <class ScalarT>
    __attribute__((always_inline)) inline ScalarT sigmoid(const ScalarT x)
    {
      using RealT = typename GridKit::ScalarTraits<ScalarT>::RealT;
      return HALF<RealT> * (ONE<RealT> + std::tanh(HALF<RealT> * MU<RealT> * x));
    }

    /**
     * @brief Smooth one-sided ramp function
     *
     * Smooth approximation to max(x, 0), using a stable softplus form with
     * the same scale as the rest of CommonMath.
     *
     * @tparam ScalarT - scalar data type
     *
     * @param[in] x - expected to be of order 1
     * @return value of the smooth ramp function
     */
    template <class ScalarT>
    __attribute__((always_inline)) inline ScalarT ramp(const ScalarT x)
    {
      using RealT = typename GridKit::ScalarTraits<ScalarT>::RealT;

      RealT   mu = MU<RealT>;
      ScalarT a  = std::abs(mu * x);
      return HALF<RealT> * (x + a / mu) + std::log1p(std::exp(-a)) / mu;
    }

    /**
     * @brief Smooth one-sided quadratic ramp
     *
     * Smooth approximation to max(x, 0)^2 via a sigmoid-gated quadratic.
     * Used for IEEE-style quadratic saturation curves.
     *
     * @note Eventually a enzyme specialization for an exact implementation
     *       would be nice, since the piecewise definition is C^1 continuous
     *
     * @tparam ScalarT - scalar data type
     *
     * @param[in] x - input signal
     * @return value of the quadratic ramp
     */
    template <class ScalarT>
    __attribute__((always_inline)) inline ScalarT qramp(const ScalarT x)
    {
      return x * x * sigmoid(x);
    }

    /// Device SatFunc codes for two-point saturation curves.
    enum class SaturationType : std::size_t
    {
      ScaledQuadratic = 1,
      Quadratic       = 2
    };

    /**
     * @brief Fit B (x - A)^2 to S(x) or x S(x) on the increasing branch.
     *
     * Two zero factors disable saturation. A single zero locates the knee.
     * Return false for invalid data so the component can report it in verify().
     */
    template <typename RealT>
    [[nodiscard]] inline bool saturationCoefficients(RealT x1, RealT s1, RealT x2, RealT s2, SaturationType type, RealT& a, RealT& b)
    {
      a = b = ZERO<RealT>;
      if (type != SaturationType::Quadratic && type != SaturationType::ScaledQuadratic)
      {
        return false;
      }
      if (s1 == ZERO<RealT> && s2 == ZERO<RealT>)
      {
        return true;
      }
      if (!std::isfinite(x1) || !std::isfinite(x2) || !std::isfinite(s1) || !std::isfinite(s2)
          || !(x1 > ZERO<RealT> && x2 > ZERO<RealT> && s1 >= ZERO<RealT> && s2 >= ZERO<RealT>
               && ((x1 < x2 && s1 < s2) || (x2 < x1 && s2 < s1))))
      {
        return false;
      }

      // Preserve the reference point of each fit to avoid shifting the
      // initial state near regulator limits. Never divide by a zero ordinate.
      if (type == SaturationType::ScaledQuadratic)
      {
        s1 *= x1;
        s2 *= x2;
      }
      if (s2 == ZERO<RealT> || (type == SaturationType::ScaledQuadratic && s1 != ZERO<RealT>) )
      {
        std::swap(x1, x2);
        std::swap(s1, s2);
      }
      const RealT ratio = std::sqrt(s1 / s2);
      if (!std::isfinite(ratio) || ratio == ONE<RealT>)
      {
        return false;
      }
      const RealT knee = (ratio * x2 - x1) / (ratio - ONE<RealT>);
      const RealT gain = s2 / ((x2 - knee) * (x2 - knee));
      if (!std::isfinite(knee) || !std::isfinite(gain) || gain == ZERO<RealT>)
      {
        return false;
      }
      a = knee;
      b = gain;
      return true;
    }

    /// Saturation factor S(x) for a machine flux or internal voltage.
    template <typename ScalarT, typename RealT>
    __attribute__((always_inline)) inline ScalarT saturation(ScalarT x, RealT a, RealT b, SaturationType type)
    {
      // Keep the sparse derivative with respect to x in both modes.
      // For a scaled curve, use a unit divisor and zero weight at x <= 0.
      const RealT   quadratic = static_cast<RealT>(type == SaturationType::Quadratic);
      const RealT   scaled    = (ONE<RealT> - quadratic) * static_cast<RealT>(x > ZERO<RealT>);
      const ScalarT divisor   = (ONE<RealT> - scaled) + scaled * x;
      return b * qramp(x - a) * (quadratic + scaled / divisor);
    }

    /// Exciter contribution x S(x). Evaluate the scaled curve without division.
    template <typename ScalarT, typename RealT>
    __attribute__((always_inline)) inline ScalarT saturationContribution(ScalarT x, RealT a, RealT b, SaturationType type)
    {
      const RealT quadratic = static_cast<RealT>(type == SaturationType::Quadratic);
      return b * qramp(x - a) * ((ONE<RealT> - quadratic) + quadratic * x);
    }

    /// With automatic Ke, choose the gain that gives Vrmax / 10 at equilibrium.
    template <typename RealT>
    [[nodiscard]] inline std::optional<RealT> effectiveExciterGain(RealT ke, RealT vrmax, RealT voltage, RealT contribution)
    {
      if (ke != ZERO<RealT>)
      {
        return ke;
      }
      if (voltage == ZERO<RealT>)
      {
        return std::nullopt;
      }
      const RealT gain = (vrmax / RealT{10} - contribution) / voltage;
      if (!std::isfinite(gain))
      {
        return std::nullopt;
      }
      return gain;
    }

    /**
     * @brief Smooth binary maximum function
     *
     * Smooth approximation to max(x, y), composed from the smooth ramp
     * function.
     *
     * @tparam LeftT - scalar type of x
     * @tparam RightT - scalar type of y
     *
     * @param[in] x - First input signal
     * @param[in] y - Second input signal
     * @return Smooth maximum of x and y
     *
     * @note The two input types intentionally may differ. Model equations
     * often compare a differentiable state or signal with a plain real
     * parameter, limit, or literal bound. Keeping both template parameters
     * lets the expression promote to the differentiable scalar type without
     * forcing callers to cast every parameter.
     */
    template <class LeftT, class RightT>
    __attribute__((always_inline)) inline auto max(
        const LeftT  x,
        const RightT y)
    {
      return y + ramp(x - y);
    }

    /**
     * @brief Smooth binary minimum function
     *
     * Smooth approximation to min(x, y), composed from the smooth ramp
     * function.
     *
     * @tparam LeftT - scalar type of x
     * @tparam RightT - scalar type of y
     *
     * @param[in] x - First input signal
     * @param[in] y - Second input signal
     * @return Smooth minimum of x and y
     *
     * @note The two input types intentionally may differ. Model equations
     * often compare a differentiable state or signal with a plain real
     * parameter, limit, or literal bound. Keeping both template parameters
     * lets the expression promote to the differentiable scalar type without
     * forcing callers to cast every parameter.
     */
    template <class LeftT, class RightT>
    __attribute__((always_inline)) inline auto min(
        const LeftT  x,
        const RightT y)
    {
      return x - ramp(x - y);
    }

    /**
     * @brief Smooth clamp function
     *
     * Smooth approximation to min(max(x, lower), upper), composed from the
     * smooth ramp function. Lower and upper bounds may be independent types
     * (e.g. constant Real bounds or algebraic-variable bounds).
     *
     * @tparam ScalarT - scalar data type of the input signal
     * @tparam LowerT - data type of the lower bound
     * @tparam UpperT - data type of the upper bound
     *
     * @param[in] x - expected to be of order 1
     * @param[in] lower - Lower limit
     * @param[in] upper - Upper limit
     * @return value of the smooth clamp function
     */
    template <class ScalarT, typename LowerT, typename UpperT>
    __attribute__((always_inline)) inline auto clamp(
        const ScalarT x,
        const LowerT  lower,
        const UpperT  upper)
    {
      assert(lower <= upper);
      return lower + ramp(x - lower) - ramp(x - upper);
    }

    /**
     * @brief Smooth Type 1 no-offset two-sided deadband function
     *
     * Smooth approximation to a deadband that returns zero inside the band and
     * passes the input through unchanged outside the band.
     *
     * @tparam ScalarT - scalar data type
     * @tparam RealT - Real data type (see GridKit::ScalarTraits<ScalarT>::RealT)
     *
     * @param[in] x - Input signal
     * @param[in] lower - Lower breakpoint
     * @param[in] upper - Upper breakpoint
     * @return Smooth no-offset deadbanded value
     */
    template <class ScalarT, typename RealT>
    __attribute__((always_inline)) inline ScalarT deadband1(
        const ScalarT x,
        const RealT   lower,
        const RealT   upper)
    {
      assert(lower <= upper);
      return x * (sigmoid(lower - x) + sigmoid(x - upper));
    }

    /**
     * @brief Smooth Type 2 offset two-sided deadband function
     *
     * Smooth approximation to x - min(max(x, lower), upper), composed from the
     * smooth ramp function.
     *
     * @tparam ScalarT - scalar data type
     * @tparam RealT - Real data type (see GridKit::ScalarTraits<ScalarT>::RealT)
     *
     * @param[in] x - Input signal
     * @param[in] lower - Lower breakpoint
     * @param[in] upper - Upper breakpoint
     * @return Smooth offset deadbanded value
     */
    template <class ScalarT, typename RealT>
    __attribute__((always_inline)) inline ScalarT deadband2(
        const ScalarT x,
        const RealT   lower,
        const RealT   upper)
    {
      assert(lower <= upper);
      return ramp(x - upper) - ramp(-(x - lower));
    }

    /**
     * @brief Smooth slew-rate limiter
     *
     * Smooth approximation to min(max(f, -rate), rate).
     *
     * @tparam ScalarT - scalar data type
     * @tparam RealT - Real data type (see GridKit::ScalarTraits<ScalarT>::RealT)
     *
     * @param[in] f - Pre-limit derivative or rate signal
     * @param[in] rate - Symmetric positive rate limit
     * @return Slew-rate-limited value of f
     */
    template <class ScalarT, typename RealT>
    __attribute__((always_inline)) inline ScalarT slew(
        const ScalarT f,
        const RealT   rate)
    {
      assert(rate >= ZERO<RealT>);
      return clamp(f, -rate, rate);
    }

    /**
     * @brief Smooth linear segment contribution
     *
     * Smooth approximation to a linear segment contribution that is zero below
     * lower, linear over [lower, upper], and saturated at height above upper.
     * Callers should supply lower < upper; height may be positive or negative.
     *
     * @tparam ScalarT - scalar data type
     * @tparam RealT - Real data type (see GridKit::ScalarTraits<ScalarT>::RealT)
     *
     * @param[in] x - Input signal
     * @param[in] lower - Lower breakpoint
     * @param[in] upper - Upper breakpoint
     * @param[in] height - Saturated value above the upper breakpoint
     * @return Smooth linear segment contribution
     */
    template <class ScalarT, typename RealT>
    __attribute__((always_inline)) inline ScalarT linseg(
        const ScalarT x,
        const RealT   lower,
        const RealT   upper,
        const RealT   height)
    {
      assert(lower < upper);
      return height / (upper - lower) * (ramp(x - lower) - ramp(x - upper));
    }

    /**
     * @brief Smooth above-limit indicator
     *
     * @tparam ScalarT - Scalar data type
     * @tparam RealT - Real data type (see GridKit::ScalarTraits<ScalarT>::RealT)
     *
     * @param[in] x - State variable
     * @param[in] limit_min - Minimum limit
     * @return Smooth indicator that x is above limit_min
     */
    template <class ScalarT, typename RealT>
    __attribute__((always_inline)) inline ScalarT above(
        const ScalarT x,
        const RealT   limit_min)
    {
      return sigmoid(x - limit_min);
    }

    /**
     * @brief Smooth below-limit indicator
     *
     * @tparam ScalarT - Scalar data type
     * @tparam RealT - Real data type (see GridKit::ScalarTraits<ScalarT>::RealT)
     *
     * @param[in] x - State variable
     * @param[in] limit_max - Maximum limit
     * @return Smooth indicator that x is below limit_max
     */
    template <class ScalarT, typename RealT>
    __attribute__((always_inline)) inline ScalarT below(
        const ScalarT x,
        const RealT   limit_max)
    {
      return sigmoid(limit_max - x);
    }

    /**
     * @brief Smooth inside-limits indicator
     *
     * @tparam ScalarT - Scalar data type
     * @tparam RealT - Real data type (see GridKit::ScalarTraits<ScalarT>::RealT)
     *
     * @param[in] x - State variable
     * @param[in] limit_min - Minimum limit
     * @param[in] limit_max - Maximum limit
     * @return Smooth indicator that x is inside [limit_min, limit_max]
     */
    template <class ScalarT, typename RealT>
    __attribute__((always_inline)) inline ScalarT inside(
        const ScalarT x,
        const RealT   limit_min,
        const RealT   limit_max)
    {
      assert(limit_min <= limit_max);
      return above(x, limit_min) + below(x, limit_max) - ONE<RealT>;
    }

    /**
     * @brief Smooth outside-limits indicator
     *
     * @tparam ScalarT - Scalar data type
     * @tparam RealT - Real data type (see GridKit::ScalarTraits<ScalarT>::RealT)
     *
     * @param[in] x - State variable
     * @param[in] limit_min - Minimum limit
     * @param[in] limit_max - Maximum limit
     * @return Smooth indicator that x is outside [limit_min, limit_max]
     */
    template <class ScalarT, typename RealT>
    __attribute__((always_inline)) inline ScalarT outside(
        const ScalarT x,
        const RealT   limit_min,
        const RealT   limit_max)
    {
      assert(limit_min <= limit_max);
      return below(x, limit_min) + above(x, limit_max);
    }

    /**
     * @brief Smooth anti-windup indicator for a limited state variable
     *
     * @tparam ScalarT - Scalar data type
     * @tparam RealT - Real data type (see GridKit::ScalarTraits<ScalarT>::RealT)
     *
     * @param[in] x - State variable
     * @param[in] f - Pre-limit derivative of the state variable
     * @param[in] limit_min - Minimum limit
     * @param[in] limit_max - Maximum limit
     * @return Scalar value in [0, 1]: 1 when dynamics should pass through,
     *         0 when integration should be blocked.
     */
    template <class ScalarT, typename RealT>
    __attribute__((always_inline)) inline ScalarT indicator(
        const ScalarT x,
        const ScalarT f,
        const RealT   limit_min,
        const RealT   limit_max)
    {
      assert(limit_min <= limit_max);

      ScalarT above_min = above(x, limit_min);
      ScalarT below_max = below(x, limit_max);

      return above_min * below_max +                  //
             (ONE<RealT> - below_max) * sigmoid(-f) + //
             (ONE<RealT> - above_min) * sigmoid(f);
    }

    /**
     * @brief Smooth anti-windup limited derivative
     *
     * Applies the smooth anti-windup indicator gate to a pre-limit derivative.
     * The returned value approximates the conditional-integration rule that
     * passes interior dynamics, passes restoring motion from saturated limits,
     * and blocks motion that would push further into saturation.
     *
     * @tparam ScalarT - Scalar data type
     * @tparam RealT - Real data type (see GridKit::ScalarTraits<ScalarT>::RealT)
     *
     * @param[in] x - Limited state or limited output signal
     * @param[in] f - Pre-limit derivative
     * @param[in] limit_min - Minimum limit
     * @param[in] limit_max - Maximum limit
     * @return Smooth anti-windup limited derivative
     */
    template <class ScalarT, typename RealT>
    __attribute__((always_inline)) inline ScalarT antiwindup(
        const ScalarT x,
        const ScalarT f,
        const RealT   limit_min,
        const RealT   limit_max)
    {
      return indicator(x, f, limit_min, limit_max) * f;
    }

    /**
     * @brief First-order lead-lag control block
     *
     * @tparam ScalarT - Scalar data type
     * @tparam RealT - Real data type (see GridKit::ScalarTraits<ScalarT>::RealT)
     *
     * @param[in] input - Input signal
     * @param[in] state - Lag state
     * @param[in] t_lead - Lead time constant
     * @param[in] t_lag - Nonzero lag time constant
     * @return Lead-lag output for the supplied input and state
     */
    template <class ScalarT, typename RealT>
    __attribute__((always_inline)) inline ScalarT leadlag(
        const ScalarT input,
        const ScalarT state,
        const RealT   t_lead,
        const RealT   t_lag)
    {
      assert(t_lag != ZERO<RealT>);
      return state + (t_lead / t_lag) * (input - state);
    }
  } // namespace Math
} // namespace GridKit
