#pragma once

#include <GridKit/AutomaticDifferentiation/Enzyme/DfDy.hpp>

namespace GridKit::Enzyme::Sparse
{
  /// The coupling kernel uses the same sparse differentiation as the internal residual.
  template <typename model_type, MemberFunctions function>
  using DhDy = DfDy<model_type, function>;
} // namespace GridKit::Enzyme::Sparse
