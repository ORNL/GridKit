#pragma once

#include <algorithm>
#include <functional>
#include <string>
#include <utility>
#include <vector>

#include <GridKit/AutomaticDifferentiation/Enzyme/EnzymeDefinitions.hpp>

namespace GridKit::PhasorDynamics::steady
{
  struct Equation
  {
    std::string                                 name;
    std::vector<size_t>                         fields;
    std::function<double(const double*)>        residual;
    std::function<void(const double*, double*)> gradient;
  };

  // Differentiate the concrete callable before erasing its type.
  template <class Function, size_t N>
  struct Kernel
  {
    static double evaluate(const Function* fn, const double* x)
    {
      return [&]<size_t... I>(std::index_sequence<I...>)
      { return (*fn)(x[I]...); }(std::make_index_sequence<N>{});
    }
  };

  template <class Function, class... Indices>
  Equation equation(std::string name, Function fn, Indices... indices)
  {
    using K = Kernel<Function, sizeof...(indices)>;
    return {
        std::move(name), {indices...}, [fn](const double* x)
        { return K::evaluate(&fn, x); },
        [fn](const double* x, double* gradient)
        {
          std::fill_n(gradient, sizeof...(indices), 0.0);
          Enzyme::Sparse::__enzyme_autodiff<void>((void*) K::evaluate,
                                                  enzyme_const,
                                                  static_cast<const void*>(&fn),
                                                  enzyme_dup,
                                                  x,
                                                  gradient);
        }};
  }
} // namespace GridKit::PhasorDynamics::steady
