#pragma once

#include <array>

#include <GridKit/AutomaticDifferentiation/Enzyme/EnzymeDefinitions.hpp>

namespace GridKit::Gas
{
  template <auto Function, typename ModelT, std::size_t N>
  static double partial(const ModelT* model, const std::array<double, N>& x, std::size_t column)
  {
    std::array<double, N> seed{};
    seed[column] = 1;
    return Enzyme::Sparse::__enzyme_fwddiff<double>((void*) Function, enzyme_const, model, enzyme_dup, x.data(), seed.data());
  }

} // namespace GridKit::Gas
