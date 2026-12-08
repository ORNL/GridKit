#include <GridKit/Model/PhasorDynamics/SteadyState/SteadyStateEnzyme.hpp>

#include "LoadZImpl.hpp"

namespace GridKit::PhasorDynamics
{
  template <typename scalar_type, typename index_type>
  __attribute__((always_inline)) inline int LoadZ<scalar_type, index_type>::evaluateSteadyStateResidual(
      const ScalarT* y, const ScalarT*, const ScalarT* wb, const ScalarT*, ScalarT* f)
  {
    using Rows = LoadZSteadyStateEquations;

    const auto current               = terminalCurrent(wb[0], wb[1]);
    f[static_cast<size_t>(Rows::IR)] = y[0] - current[0];
    f[static_cast<size_t>(Rows::II)] = y[1] - current[1];
    return 0;
  }

  void bindSteadyState(SteadyStateLayout& layout, LoadZ<double, size_t>& model, const LoadZData<double, size_t>& data)
  {
    using Rows = LoadZSteadyStateEquations;

    const Model::InitialValueReader state(data, "LoadZ");
    if (!state.readBool(LoadZInitialValues::in_service).value_or(true))
      throw std::invalid_argument(data.label() + ": offline device is unsupported by dynamic initialization");

    const auto t = layout.terminal(0, "ir", "ii");
    layout.component<Rows>(model, {t.ir, t.ii}, {{t.ir, t.vr, t.vi}, {t.ii, t.vr, t.vi}});
  }
} // namespace GridKit::PhasorDynamics
