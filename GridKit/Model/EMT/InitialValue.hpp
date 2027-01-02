/**
 * @file InitialValue.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Initial values of EMT variables.
 */

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <span>
#include <vector>

#include <GridKit/Constants.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Real and imaginary parts
    template <typename real_type>
    using Pair = std::array<real_type, 2>;

    /// Magnitude of a complex value
    template <typename real_type>
    real_type magnitude(const Pair<real_type>& value)
    {
      return std::hypot(value[0], value[1]);
    }

    template <typename real_type>
    inline constexpr real_type INITIAL_STATE_TOLERANCE = static_cast<real_type>(1e-9);

    /// Real values (omega = 0) or peak phasors at the initial time
    template <typename real_type>
    struct InitialValue
    {
      using RealT = real_type;

      RealT                    omega{ZERO<RealT>}; ///< Angular frequency [rad/s]
      std::vector<Pair<RealT>> values;

      /// Set `y` and `yp` to the values and their derivatives at the initial time
      int initialize(std::span<RealT> y, std::span<RealT> yp) const
      {
        if (!std::isfinite(omega) || omega < ZERO<RealT>
            || values.size() != y.size() || values.size() != yp.size())
        {
          return -1;
        }
        for (size_t entry = 0; entry < values.size(); ++entry)
        {
          y[entry]  = values[entry][0];
          yp[entry] = -omega * values[entry][1];
          if (!std::isfinite(y[entry]) || !std::isfinite(yp[entry]))
          {
            return -1;
          }
        }
        return 0;
      }

      /// Compare frequencies relative to their scale. DC only matches DC.
      bool sameFrequency(RealT frequency) const
      {
        return std::abs(omega - frequency)
               <= INITIAL_STATE_TOLERANCE<RealT> * std::max(omega, frequency);
      }

      /// Whether both are the same waveforms
      bool matches(const InitialValue& other) const
      {
        if (values.size() != other.values.size() || !std::isfinite(omega)
            || !std::isfinite(other.omega) || omega < ZERO<RealT> || other.omega < ZERO<RealT>)
        {
          return false;
        }
        const bool same_frequency = sameFrequency(other.omega);
        for (size_t entry = 0; entry < values.size(); ++entry)
        {
          const auto& value    = values[entry];
          const auto& expected = other.values[entry];

          // Waveforms of different frequencies match only where both are zero
          const RealT actual    = magnitude(value);
          const RealT reference = magnitude(expected);
          if (!std::isfinite(actual) || !std::isfinite(reference))
          {
            return false;
          }
          const RealT largest = std::max(actual, reference);
          RealT       error   = largest;
          if (same_frequency)
          {
            error = std::hypot(value[0] - expected[0], value[1] - expected[1]);
          }
          if (error > INITIAL_STATE_TOLERANCE<RealT> * std::max(ONE<RealT>, largest))
          {
            return false;
          }
        }
        return true;
      }
    };
  } // namespace EMT
} // namespace GridKit
