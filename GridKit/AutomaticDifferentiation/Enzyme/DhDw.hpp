#pragma once

#include <GridKit/AutomaticDifferentiation/Enzyme/DfDw.hpp>

namespace GridKit::Enzyme::Sparse
{
  /// The coupling kernel uses the same sparse differentiation as the internal residual.
  template <typename model_type, MemberFunctions function>
  using DhDw = DfDw<model_type, function>;
} // namespace GridKit::Enzyme::Sparse
