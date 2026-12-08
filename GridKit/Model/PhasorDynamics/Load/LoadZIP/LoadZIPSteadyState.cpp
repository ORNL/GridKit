#include <GridKit/Model/PhasorDynamics/SteadyState/SteadyStateEnzyme.hpp>

#include "LoadZIPImpl.hpp"

namespace GridKit::PhasorDynamics
{
  template <typename scalar_type, typename index_type>
  bool LoadZIP<scalar_type, index_type>::validSteadyState(const ScalarT*, const ScalarT* wb, const ScalarT*) const
  {
    return std::hypot(wb[0], wb[1]) > ZERO<RealT>;
  }

  template <typename scalar_type, typename index_type>
  __attribute__((always_inline)) inline int LoadZIP<scalar_type, index_type>::evaluateSteadyStateResidual(
      const ScalarT* y, const ScalarT*, const ScalarT*, const ScalarT*, ScalarT* f)
  {
    using Rows                       = LoadZIPSteadyStateEquations;
    f[static_cast<size_t>(Rows::IR)] = y[0];
    f[static_cast<size_t>(Rows::II)] = y[1];
    return 0;
  }

  void bindSteadyState(SteadyStateLayout& layout, LoadZIP<double, size_t>& model, const LoadZIPData<double, size_t>& data)
  {

    const auto                      t = layout.terminal(0, "ir", "ii", true);
    const Model::InitialValueReader state(data, "LoadZIP");
    const bool                      offline = !state.readBool(LoadZIPInitialValues::in_service).value_or(true);
    layout.component<LoadZIPSteadyStateEquations>(model, {t.ir, t.ii}, {{t.ir}, {t.ii}}, {offline, offline});
    layout.check("nominal voltage must be positive");
  }
} // namespace GridKit::PhasorDynamics
