#include <GridKit/Model/PhasorDynamics/SteadyState/SteadyStateEnzyme.hpp>

#include "Tgov1Impl.hpp"

namespace GridKit::PhasorDynamics::Governor
{
  template <typename scalar_type, typename index_type>
  bool Tgov1<scalar_type, index_type>::validSteadyState(const ScalarT* y, const ScalarT*, const ScalarT* ws) const
  {
    return validValvePosition(valvePosition(y[static_cast<size_t>(Tgov1SignalOutputs::pmech)], ws[static_cast<size_t>(Tgov1SignalInputs::speed)]));
  }

  template <typename scalar_type, typename index_type>
  __attribute__((always_inline)) inline int Tgov1<scalar_type, index_type>::evaluateSteadyStateResidual(
      const ScalarT* y, const ScalarT*, const ScalarT*, const ScalarT* ws, ScalarT* f)
  {
    using Rows    = Tgov1SteadyStateEquations;
    using Inputs  = Tgov1SignalInputs;
    using Outputs = Tgov1SignalOutputs;

    const auto speed                    = ws[static_cast<size_t>(Inputs::speed)];
    f[static_cast<size_t>(Rows::DROOP)] = ws[static_cast<size_t>(Inputs::pref)] - referencePower(valvePosition(y[static_cast<size_t>(Outputs::pmech)], speed), speed);
    return 0;
  }
} // namespace GridKit::PhasorDynamics::Governor

namespace GridKit::PhasorDynamics
{
  void bindSteadyState(SteadyStateLayout& layout, Governor::Tgov1<double, size_t>& model, const Governor::Tgov1Data<double, size_t>& data)
  {
    using Rows    = Governor::Tgov1SteadyStateEquations;
    using Inputs  = Governor::Tgov1SignalInputs;
    using Outputs = Governor::Tgov1SignalOutputs;

    if (const auto checks = model.verifyParameters(); !checks.passed())
      throw std::invalid_argument(data.label() + ": " + checks.errors().front());

    layout.requireConnection(data, Outputs::pmech);
    layout.fixWhenDisconnected(data, Inputs::speed);
    layout.component<Rows>(model);
    layout.check("equilibrium valve position outside [Pvmin, Pvmax]");
  }
} // namespace GridKit::PhasorDynamics
