/**
 * @file PllEquations.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Phase-locked loop equations of the EMT models that track a bus voltage.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <complex>
#include <numbers>

#include <GridKit/Constants.hpp>
#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/EMT/ComponentData.hpp>
#include <GridKit/Model/EMT/Operators/Reference/ThreePhase.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Synchronous-reference-frame phase-locked loop on a three-phase voltage
    template <typename RealT>
    struct PllEquations
    {
      RealT Kp{ZERO<RealT>}; ///< Proportional gain [rad/(V s)]
      RealT Ki{ZERO<RealT>}; ///< Integral gain [rad/(V s^2)]

      /// Check that the gains are positive
      void verify(Model::ConfigurationChecks& checks) const
      {
        checks.check(Kp > ZERO<RealT>, "Kp must be positive");
        checks.check(Ki > ZERO<RealT>, "Ki must be positive");
      }

      /// True if `v` is zero, or balanced with phase a at angle `theta` and frequency `omega`
      static bool tracks(const InitialValue<RealT>& v, RealT theta, RealT omega)
      {
        const RealT shift = TWO<RealT> * std::numbers::pi_v<RealT> / THREE<RealT>;
        const RealT peak  = std::abs(v.values[0]);
        if (peak > ZERO<RealT> && std::abs(v.omega - omega) > INITIAL_STATE_TOLERANCE<RealT> * std::max(ONE<RealT>, std::abs(omega)))
        {
          return false;
        }
        return v.matches({v.omega, {std::polar(peak, theta), std::polar(peak, theta - shift), std::polar(peak, theta + shift)}});
      }

      /**
       * @brief Frequency of the loop and derivative of its integrator state.
       *
       * @tparam T Scalar type of the kernel.
       * @param[in] v Voltage, phases a, b and c.
       * @param[in] theta Angle [rad].
       * @param[in] x Integrator state [rad/s].
       * @param[in] omega_base System frequency base [rad/s].
       * @param[out] omega Frequency [rad/s].
       * @param[out] x_rate Derivative of `x`.
       */
      template <typename T>
      [[gnu::always_inline]] void evaluate(const T* v, T theta, T x, RealT omega_base, T& omega, T& x_rate) const
      {
        const T vq = park(v, theta).q;

        omega  = omega_base + Kp * vq + x;
        x_rate = Ki * vq;
      }
    };
  } // namespace EMT
} // namespace GridKit
