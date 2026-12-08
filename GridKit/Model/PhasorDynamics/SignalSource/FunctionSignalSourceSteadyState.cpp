#include <GridKit/Model/PhasorDynamics/SteadyState/SteadyStateEnzyme.hpp>

#include "FunctionSignalSourceImpl.hpp"

namespace GridKit::PhasorDynamics
{
  template <typename scalar_type, typename index_type>
  __attribute__((always_inline)) inline int FunctionSignalSource<scalar_type, index_type>::evaluateSteadyStateResidual(
      const ScalarT* y, const ScalarT*, const ScalarT*, const ScalarT*, ScalarT* f)
  {
    using Rows    = FunctionSignalSourceSteadyStateEquations;
    using Outputs = FunctionSignalSourceSignalOutputs;

    f[static_cast<size_t>(Rows::REAL)]      = y[static_cast<size_t>(Outputs::sr)] - f_real_(0.0);
    f[static_cast<size_t>(Rows::IMAGINARY)] = y[static_cast<size_t>(Outputs::si)] - f_imag_(0.0);
    return 0;
  }

  void bindSteadyState(SteadyStateLayout& layout, FunctionSignalSource<double, size_t>& model, const FunctionSignalSourceData<double, size_t>&)
  {
    using Rows    = FunctionSignalSourceSteadyStateEquations;
    using Outputs = FunctionSignalSourceSignalOutputs;

    layout.component<Rows>(model, {}, {{layout.field(Outputs::sr)}, {layout.field(Outputs::si)}});
  }
} // namespace GridKit::PhasorDynamics
