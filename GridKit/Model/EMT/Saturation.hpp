/**
 * @file Saturation.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Saturation curve of a variable in a residual that is linear otherwise.
 */

#pragma once

#include <cstdint>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Constants.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Curve of slope one up to its knees at plus and minus `knee`, and slope `1 + gain` beyond them
    template <typename real_type>
    struct SaturationCurve
    {
      using RealT = real_type;

      /// Value of the curve at `y`
      template <typename T>
      [[gnu::always_inline]] T value(T y) const
      {
        return y + gain * (Math::ramp(y - knee) - Math::ramp(-y - knee));
      }

      /// Slope of the curve at `y` above one
      [[gnu::always_inline]] RealT addedSlope(RealT y) const
      {
        return gain * (Math::sigmoid(y - knee) + Math::sigmoid(-y - knee));
      }

      RealT knee{ZERO<RealT>};
      RealT gain{ZERO<RealT>};
    };

    /// One nonlinear current in a winding equation.
    template <typename RealT, typename IdxT>
    struct Saturation
    {
      IdxT                   row;
      IdxT                   variable;
      RealT                  scale;
      SaturationCurve<RealT> curve;
      IdxT                   entry{};
    };
  } // namespace EMT
} // namespace GridKit
