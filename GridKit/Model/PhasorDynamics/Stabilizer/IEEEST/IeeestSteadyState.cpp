#include <GridKit/Model/PhasorDynamics/SteadyState/SteadyStateEnzyme.hpp>

#include "IeeestImpl.hpp"

namespace GridKit::PhasorDynamics::Stabilizer
{
  template <typename scalar_type, typename index_type>
  __attribute__((always_inline)) inline int Ieeest<scalar_type, index_type>::evaluateSteadyStateResidual(
      const ScalarT* y, const ScalarT*, const ScalarT*, const ScalarT* ws, ScalarT* f)
  {
    using Rows    = IeeestSteadyStateEquations;
    using Inputs  = IeeestSignalInputs;
    using Outputs = IeeestSignalOutputs;

    f[static_cast<size_t>(Rows::OUTPUT)] = y[static_cast<size_t>(Outputs::output)] - equilibriumOutput(ws[static_cast<size_t>(Inputs::input)]);
    return 0;
  }
} // namespace GridKit::PhasorDynamics::Stabilizer

namespace GridKit::PhasorDynamics
{
  void bindSteadyState(SteadyStateLayout& layout, Stabilizer::Ieeest<double, size_t>& model, const Stabilizer::IeeestData<double, size_t>& data)
  {
    using Rows   = Stabilizer::IeeestSteadyStateEquations;
    using Inputs = Stabilizer::IeeestSignalInputs;

    layout.requireConnection(data, Inputs::input);
    layout.component<Rows>(model);
  }
} // namespace GridKit::PhasorDynamics
