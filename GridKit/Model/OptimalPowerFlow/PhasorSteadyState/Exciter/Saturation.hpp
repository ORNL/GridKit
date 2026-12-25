/**
 * @file Saturation.hpp
 * @brief Quadratic saturation coefficients for IEEET1 and ESDC1A.
 */

#pragma once

#include <cmath>
#include <utility>

#include <GridKit/Constants.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace PhasorSteadyState
    {

      /// Fit SB * qramp(E - SA) through the two specified values of E * Se.
      template <typename RealT>
      std::pair<RealT, RealT> exciterSaturation(RealT E1, RealT Se1, RealT E2, RealT Se2)
      {
        if (Se1 == ZERO<RealT> && Se2 == ZERO<RealT>)
        {
          return {ZERO<RealT>, ZERO<RealT>};
        }
        if (Se1 > Se2)
        {
          std::swap(E1, E2);
          std::swap(Se1, Se2);
        }
        const RealT ratio = std::sqrt((Se1 * E1) / (Se2 * E2));
        const RealT SA    = (E1 - ratio * E2) / (ONE<RealT> - ratio);
        return {SA, Se2 * E2 / ((E2 - SA) * (E2 - SA))};
      }
    } // namespace PhasorSteadyState
  } // namespace OptimalPowerFlow
} // namespace GridKit
