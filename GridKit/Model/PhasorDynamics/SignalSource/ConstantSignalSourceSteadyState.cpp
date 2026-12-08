#include <GridKit/Model/PhasorDynamics/SteadyState/SteadyStateEnzyme.hpp>

#include "ConstantSignalSourceImpl.hpp"

namespace GridKit::PhasorDynamics
{
  template <typename scalar_type, typename index_type>
  __attribute__((always_inline)) inline int ConstantSignalSource<scalar_type, index_type>::evaluateSteadyStateResidual(
      const ScalarT* y, const ScalarT*, const ScalarT*, const ScalarT*, ScalarT* f)
  {
    using Rows    = ConstantSignalSourceSteadyStateEquations;
    using Outputs = ConstantSignalSourceSignalOutputs;

    const auto sr = real(), si = imag();
    f[static_cast<size_t>(Rows::REAL)]      = y[static_cast<size_t>(Outputs::sr)] - sr;
    f[static_cast<size_t>(Rows::IMAGINARY)] = y[static_cast<size_t>(Outputs::si)] - si;
    return 0;
  }

  void bindSteadyState(SteadyStateLayout& layout, ConstantSignalSource<double, size_t>& model, const ConstantSignalSourceData<double, size_t>&)
  {
    using Rows    = ConstantSignalSourceSteadyStateEquations;
    using Outputs = ConstantSignalSourceSignalOutputs;

    layout.component<Rows>(model, {}, {{layout.field(Outputs::sr)}, {layout.field(Outputs::si)}});
  }
} // namespace GridKit::PhasorDynamics
