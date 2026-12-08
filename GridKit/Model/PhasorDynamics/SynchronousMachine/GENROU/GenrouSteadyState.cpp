#include <GridKit/Model/PhasorDynamics/SteadyState/SteadyStateEnzyme.hpp>

#include "GenrouImpl.hpp"

namespace GridKit::PhasorDynamics
{
  template <typename scalar_type, typename index_type>
  __attribute__((always_inline)) inline int Genrou<scalar_type, index_type>::evaluateSteadyStateResidual(
      const ScalarT* y, const ScalarT*, const ScalarT* wb, const ScalarT* ws, ScalarT* f)
  {
    using Rows    = GenrouSteadyStateEquations;
    using Inputs  = GenrouSignalInputs;
    using Outputs = GenrouSignalOutputs;

    const auto point                         = equilibrium(wb[0], wb[1], y[1], y[2]);
    f[static_cast<size_t>(Rows::FIELD)]      = ws[static_cast<size_t>(Inputs::efd)] - point.efd;
    f[static_cast<size_t>(Rows::MECHANICAL)] = ws[static_cast<size_t>(Inputs::pmech)] - point.pmech;
    f[static_cast<size_t>(Rows::SPEED)]      = y[static_cast<size_t>(Outputs::speed)];
    return 0;
  }

  void bindSteadyState(SteadyStateLayout& layout, Genrou<double, size_t>& model, const GenrouData<double, size_t>& data)
  {
    using Rows    = GenrouSteadyStateEquations;
    using Inputs  = GenrouSignalInputs;
    using Outputs = GenrouSignalOutputs;

    const Model::InitialValueReader state(data, "Genrou");
    if (!state.readBool(GenrouInitialValues::in_service).value_or(true))
      throw std::invalid_argument(data.label() + ": offline device is unsupported by dynamic initialization");

    const auto t     = layout.terminal(0, "ir", "ii", true);
    const auto speed = layout.field(Outputs::speed);
    layout.component<Rows>(model, {t.ir, t.ii}, {{layout.field(Inputs::efd), t.vr, t.vi, t.ir, t.ii}, {layout.field(Inputs::pmech), t.vr, t.vi, t.ir, t.ii}, {speed}});
  }
} // namespace GridKit::PhasorDynamics
