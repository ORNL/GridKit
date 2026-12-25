/**
 * @file PwmImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of EMT pulse-width modulation.
 *
 * The model equations are in the `README.md` of this directory.
 */

#pragma once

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
     * @param[in] data Carrier, alignment, zero-sequence signal and smoothing scale.
     */
    template <typename real_type, typename index_type, size_t LEGS>
    Pwm<real_type, index_type, LEGS>::Pwm(const ModelDataT& data)
      : fc_(data.fc),
        alignment_(data.alignment),
        injection_(data.injection),
        k0_(data.k0),
        mu_(data.mu)
    {
      constexpr RealT PI = std::numbers::pi_v<RealT>;

      if (fc_ <= ZERO<RealT> || mu_ <= ZERO<RealT>)
      {
        return;
      }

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

    /**
     * @brief Check the carrier, the smoothing scale, the alignment and the zero-sequence signal.
     *
     * @return The failed checks.
     */
    template <typename real_type, typename index_type, size_t LEGS>
    Model::ConfigurationChecks Pwm<real_type, index_type, LEGS>::verify() const
    {
      Model::ConfigurationChecks checks("Pwm");
      checks.check(fc_ > ZERO<RealT> && mu_ > ZERO<RealT>, "fc and mu must be positive");
      checks.check(LEGS == 3 || !injection_, "injection requires three legs");
      checks.check(alignment_ >= ZERO<RealT> && alignment_ <= ONE<RealT>, "alignment must be between 0 and 1");
      checks.check(k0_ >= ZERO<RealT> && k0_ <= ONE<RealT>, "k0 must be between 0 and 1");
      return checks;
    }

    /**
     * @brief Switching functions of the modulation signals at time `t`.
     *
     * @tparam series Series that evaluates the switching functions.
     * @tparam T Scalar type of the kernel.
     * @param[in] m Modulation signal of each leg.
     * @param[in] t Time [s].
     * @param[out] s Switching function of the upper switch of each leg.
     *
     * @pre The modulation signals give duty ratios between 0 and 1.
     */
    template <typename real_type, typename index_type, size_t LEGS>
    template <PwmSeries series, typename T>
    [[gnu::always_inline]] void Pwm<real_type, index_type, LEGS>::switching(const T* m, RealT t, T* s) const
    {
      T m0{ZERO<RealT>};
      if (LEGS == 3 && injection_)
      {
        const T m_max = Math::max(Math::max(m[0], m[1]), m[2]);
        const T m_min = Math::min(Math::min(m[0], m[1]), m[2]);
        m0            = -(ONE<RealT> - TWO<RealT> * k0_ + k0_ * m_max + (ONE<RealT> - k0_) * m_min);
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
          const T d = s[n];
          const T a = alignment_ * (ONE<RealT> - d);
          T       pulses{ZERO<RealT>};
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
          const T d = s[n];
          const T a = alignment_ * (ONE<RealT> - d);
          s[n]      = d + harmonicSum(TWO_PI * (t * fc_ - a)) - harmonicSum(TWO_PI * (t * fc_ - a - d));
        }
      }
    }

    /**
     * @brief Switching functions at time `t` by the series that the carrier selects.
     *
     * @tparam T Scalar type of the kernel.
     * @param[in] m Modulation signal of each leg.
     * @param[in] t Time [s].
     * @param[out] s Switching function of the upper switch of each leg.
     */
    template <typename real_type, typename index_type, size_t LEGS>
    template <typename T>
    void Pwm<real_type, index_type, LEGS>::switching(const T* m, RealT t, T* s) const
    {
      switch (series_)
      {
      case PwmSeries::pulses:
        switching<PwmSeries::pulses>(m, t, s);
        break;
      case PwmSeries::harmonics:
        switching<PwmSeries::harmonics>(m, t, s);
        break;
      case PwmSeries::duty:
        switching<PwmSeries::duty>(m, t, s);
        break;
      }
    }

    /**
     * @brief Sum over the carrier harmonics h of gain[h - 1] sin(h angle),
     *        by the Clenshaw recurrence.
     *
     * @tparam T Scalar type of the kernel.
     * @param[in] angle Angle of the carrier [rad].
     */
    template <typename real_type, typename index_type, size_t LEGS>
    template <typename T>
    [[gnu::always_inline]] T Pwm<real_type, index_type, LEGS>::harmonicSum(T angle) const
    {
      const T c = TWO<RealT> * std::cos(angle);
      T       next{ZERO<RealT>};
      T       last{ZERO<RealT>};
#pragma clang loop unroll(full)
      for (int h = HARMONICS; h > 0; --h)
      {
        const T current = gain_[static_cast<size_t>(h - 1)] + c * next - last;
        last            = next;
        next            = current;
      }
      return std::sin(angle) * next;
    }

    /**
     * @brief Call `evaluate` with the kernels of `model` at the series that the carrier selects.
     *
     * @tparam ModelT Fixed-layout model whose `internalResidual` takes the series.
     * @param[in] model Converter that owns this operator.
     * @param[in] evaluate Residual or Jacobian evaluation of a fixed-layout model.
     * @return The status of `evaluate`.
     */
    template <typename real_type, typename index_type, size_t LEGS>
    template <typename ModelT, typename EvaluateT>
    int Pwm<real_type, index_type, LEGS>::evaluate(const ModelT& model, EvaluateT evaluate) const
    {
      if (series_ == PwmSeries::pulses)
      {
        return evaluate(Kernels<ModelT, PwmSeries::pulses>{model});
      }
      if (series_ == PwmSeries::harmonics)
      {
        return evaluate(Kernels<ModelT, PwmSeries::harmonics>{model});
      }
      return evaluate(Kernels<ModelT, PwmSeries::duty>{model});
    }
  } // namespace EMT
} // namespace GridKit
