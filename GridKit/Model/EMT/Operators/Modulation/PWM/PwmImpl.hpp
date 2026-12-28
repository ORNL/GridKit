/**
 * @file PwmImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT pulse-width modulation.
 *
 * The model equations are in the `README.md` of this directory.
 */

#pragma once

#include <array>
#include <cmath>
#include <limits>
#include <numbers>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/EMT/Operators/Modulation/PWM/Pwm.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Construct the modulation and select the series for its carrier.
     *
     * The pulses are summed when the smoothing scale times the carrier period
     * is at least sqrt(2) pi. Below that the carrier harmonics are summed, and
     * the duty ratios are used alone once the ripple is below round-off.
     *
     * @param[in] reader Parameters of the converter that owns the modulation.
     */
    template <typename real_type, typename index_type, size_t LEGS>
    template <Model::ParameterData data_type>
    Pwm<real_type, index_type, LEGS>::Pwm(const Model::ParameterReader<data_type>& reader)
    {
      using ParameterT = typename data_type::Parameters;

      fc_        = reader.readReal(ParameterT::fc).value_or(fc_);
      alignment_ = reader.readReal(ParameterT::alignment).value_or(alignment_);
      mu_        = reader.readReal(ParameterT::mu).value_or(mu_);
      if constexpr (LEGS == 3)
      {
        injection_ = reader.readBool(ParameterT::injection).value_or(injection_);
        k0_        = reader.readReal(ParameterT::k0).value_or(k0_);

        injection_on_ = static_cast<RealT>(injection_);
      }

      if (fc_ <= ZERO<RealT> || mu_ <= ZERO<RealT>)
      {
        return;
      }

      constexpr RealT PI = std::numbers::pi_v<RealT>;

      c_ = mu_ / fc_;
      if (c_ >= std::numbers::sqrt2_v<RealT> * PI)
      {
        series_ = PwmSeries::pulses;
        return;
      }

      // The ripple and its duty derivative are within 8 z exp(-z), kept below a quarter of round-off
      constexpr RealT BOUND = 32.0;

      const RealT z = TWO<RealT> * PI * PI / c_;
      if (std::exp(-z) <= std::numeric_limits<RealT>::epsilon() / (BOUND * z))
      {
        return;
      }

      series_ = PwmSeries::harmonics;
      for (int h = 1; h <= HARMONICS; ++h)
      {
        const RealT zh                    = z * static_cast<RealT>(h);
        gain_[static_cast<size_t>(h - 1)] = zh / std::sinh(zh) / (PI * static_cast<RealT>(h));
      }
    }

    /// Check the carrier, the smoothing scale, the alignment and the zero-sequence signal.
    template <typename real_type, typename index_type, size_t LEGS>
    Model::ConfigurationChecks Pwm<real_type, index_type, LEGS>::verify() const
    {
      Model::ConfigurationChecks checks("Pwm");
      checks.check(fc_ > ZERO<RealT> && mu_ > ZERO<RealT>, "fc and mu must be positive");
      checks.check(alignment_ >= ZERO<RealT> && alignment_ <= ONE<RealT>, "alignment must be between 0 and 1");
      checks.check(k0_ >= ZERO<RealT> && k0_ <= ONE<RealT>, "k0 must be between 0 and 1");
      return checks;
    }

    /**
     * @brief Switching functions of the modulation signals at time `t`.
     *
     * @tparam value_type Scalar type of the kernel.
     * @tparam series Series that evaluates the switching functions.
     * @param[in] m Modulation signal of each leg.
     * @param[in] t Time [s].
     * @param[out] s Switching function of the upper switch of each leg.
     *
     * @pre The modulation signals give duty ratios between 0 and 1.
     */
    template <typename real_type, typename index_type, size_t LEGS>
    template <typename value_type, PwmSeries series>
    [[gnu::always_inline]] inline void Pwm<real_type, index_type, LEGS>::switching(const value_type* m, RealT t, value_type* s) const
    {
      value_type m0{ZERO<RealT>};
      if constexpr (LEGS == 3)
      {
        const value_type m_max = Math::max(Math::max(m[0], m[1]), m[2]);
        const value_type m_min = Math::min(Math::min(m[0], m[1]), m[2]);
        m0                     = -injection_on_ * (ONE<RealT> - TWO<RealT> * k0_ + k0_ * m_max + (ONE<RealT> - k0_) * m_min);
      }

      // Duty ratios
#pragma clang loop unroll(full)
      for (size_t n = 0; n < LEGS; ++n)
      {
        s[n] = HALF<RealT> * (ONE<RealT> + m[n] + m0);
      }

      if constexpr (series == PwmSeries::pulses)
      {
        // The window of pulses moves by one each period, and its two outer pulses fade with a smooth partition of unity
        const RealT phase = t * fc_ - std::floor(t * fc_);
        const RealT right = std::exp(-ONE<RealT> / (ONE<RealT> - phase));
        RealT       left  = ZERO<RealT>;
        if (phase > ZERO<RealT>)
        {
          left = std::exp(-ONE<RealT> / phase);
        }

        std::array<RealT, 2 * RADIUS + 1> weight;
        weight.fill(ONE<RealT>);
        weight.front() = right / (left + right);
        weight.back()  = left / (left + right);

        const RealT scale = HALF<RealT> * c_;
#pragma clang loop unroll(full)
        for (size_t n = 0; n < LEGS; ++n)
        {
          // tanh(x) - tanh(y) = tanh(x - y) (1 - tanh(x) tanh(y))
          const value_type d = s[n];
          const value_type a = alignment_ * (ONE<RealT> - d);
          value_type       pulses{ZERO<RealT>};
#pragma clang loop unroll(full)
          for (int k = -RADIUS; k <= RADIUS; ++k)
          {
            const RealT start  = phase - static_cast<RealT>(k);
            pulses            += weight[static_cast<size_t>(k + RADIUS)] * (ONE<RealT> - std::tanh(scale * (start - a)) * std::tanh(scale * (start - a - d)));
          }
          s[n] = HALF<RealT> * std::tanh(scale * d) * pulses;
        }
      }

      if constexpr (series == PwmSeries::harmonics)
      {
        constexpr RealT TWO_PI = TWO<RealT> * std::numbers::pi_v<RealT>;
#pragma clang loop unroll(full)
        for (size_t n = 0; n < LEGS; ++n)
        {
          const value_type d = s[n];
          const value_type a = alignment_ * (ONE<RealT> - d);
          s[n]               = d + harmonicSum(TWO_PI * (t * fc_ - a)) - harmonicSum(TWO_PI * (t * fc_ - a - d));
        }
      }
    }

    /**
     * @brief Switching functions at time `t` by the series that the carrier selects.
     *
     * @tparam value_type Scalar type of the kernel.
     * @param[in] m Modulation signal of each leg.
     * @param[in] t Time [s].
     * @param[out] s Switching function of the upper switch of each leg.
     */
    template <typename real_type, typename index_type, size_t LEGS>
    template <typename value_type>
    [[gnu::always_inline]] inline void Pwm<real_type, index_type, LEGS>::switching(const value_type* m, RealT t, value_type* s) const
    {
      switch (series_)
      {
      case PwmSeries::pulses:
        switching<value_type, PwmSeries::pulses>(m, t, s);
        break;
      case PwmSeries::harmonics:
        switching<value_type, PwmSeries::harmonics>(m, t, s);
        break;
      case PwmSeries::duty:
      default:
        switching<value_type, PwmSeries::duty>(m, t, s);
        break;
      }
    }

    /**
     * @brief Sum over the carrier harmonics h of gain[h - 1] sin(h angle),
     *        by the Clenshaw recurrence.
     *
     * @tparam value_type Scalar type of the kernel.
     * @param[in] angle Angle of the carrier [rad].
     */
    template <typename real_type, typename index_type, size_t LEGS>
    template <typename value_type>
    [[gnu::always_inline]] inline value_type Pwm<real_type, index_type, LEGS>::harmonicSum(value_type angle) const
    {
      const value_type c = TWO<RealT> * std::cos(angle);
      value_type       next{ZERO<RealT>};
      value_type       last{ZERO<RealT>};
#pragma clang loop unroll(full)
      for (int h = HARMONICS; h > 0; --h)
      {
        const value_type current = gain_[static_cast<size_t>(h - 1)] + c * next - last;
        last                     = next;
        next                     = current;
      }
      return std::sin(angle) * next;
    }

    /**
     * @brief Call `evaluate` with the kernels of `model` at the series that the carrier selects.
     *
     * @param[in] model Converter that owns this operator. Its internal kernel takes the series.
     * @param[in] evaluate Jacobian evaluation of a model of fixed size.
     * @return The status of `evaluate`.
     */
    template <typename real_type, typename index_type, size_t LEGS>
    template <typename model_type, typename evaluate_type>
    int Pwm<real_type, index_type, LEGS>::evaluate(const model_type& model, evaluate_type evaluate) const
    {
      if (series_ == PwmSeries::pulses)
      {
        return evaluate(Kernels<model_type, PwmSeries::pulses>{model});
      }
      if (series_ == PwmSeries::harmonics)
      {
        return evaluate(Kernels<model_type, PwmSeries::harmonics>{model});
      }
      return evaluate(Kernels<model_type, PwmSeries::duty>{model});
    }
  } // namespace EMT
} // namespace GridKit
