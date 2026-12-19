#pragma once

#include <GridKit/ScalarTraits.hpp>

namespace GridKit::PhasorDynamics::Controller
{
  /// Limit active current exactly, retaining all three Jacobian dependencies at saturation.
  template <typename T>
  [[gnu::always_inline]] inline T limitActiveCurrent(T request, T lower, T upper)
  {
    using RealT       = typename ScalarTraits<T>::RealT;
    const RealT below = static_cast<RealT>(request < lower);
    const RealT above = static_cast<RealT>(request > upper);
    return below * lower + (1 - below - above) * request + above * upper;
  }
} // namespace GridKit::PhasorDynamics::Controller
