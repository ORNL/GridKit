#include <GridKit/Model/PhasorDynamics/SteadyState/SteadyStateEnzyme.hpp>

#include "TapControllerImpl.hpp"

namespace GridKit::PhasorDynamics::Controller
{
  template <typename scalar_type, typename index_type>
  [[gnu::always_inline]] inline int TapController<scalar_type, index_type>::evaluateSteadyStateResidual(
      const ScalarT* y, const ScalarT*, const ScalarT* wb, const ScalarT*, ScalarT* f)
  {
    using Rows    = TapControllerSteadyStateEquations;
    using Outputs = TapControllerSignalOutputs;

    f[static_cast<size_t>(Rows::REGULATION)] = tapDisplacement(y[static_cast<size_t>(Outputs::tap)], wb[0], wb[1]);
    return 0;
  }
} // namespace GridKit::PhasorDynamics::Controller

namespace GridKit::PhasorDynamics
{
  void bindSteadyState(SteadyStateLayout& layout, Controller::TapController<double, size_t>& model, const Controller::TapControllerData<double, size_t>& data)
  {
    using Outputs = Controller::TapControllerSignalOutputs;
    if (const auto checks = model.verifyParameters(); !checks.passed())
      throw std::invalid_argument(data.label() + ": " + checks.errors().front());
    layout.requireConnection(data, Outputs::tap);
    layout.guess(layout.field(Outputs::tap), model.tap());
    layout.component<Controller::TapControllerSteadyStateEquations>(model);
  }
} // namespace GridKit::PhasorDynamics
