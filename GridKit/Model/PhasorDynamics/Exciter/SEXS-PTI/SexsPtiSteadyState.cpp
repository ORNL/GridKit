#include <GridKit/Model/PhasorDynamics/SteadyState/SteadyStateEnzyme.hpp>

#include "SexsPtiImpl.hpp"

namespace GridKit::PhasorDynamics::Exciter
{
  template <typename scalar_type, typename index_type>
  bool SexsPti<scalar_type, index_type>::validSteadyState(const ScalarT* y, const ScalarT*, const ScalarT*) const
  {
    return validFieldVoltage(y[static_cast<size_t>(SexsPtiSignalOutputs::efd)]);
  }

  template <typename scalar_type, typename index_type>
  __attribute__((always_inline)) inline int SexsPti<scalar_type, index_type>::evaluateSteadyStateResidual(
      const ScalarT* y, const ScalarT*, const ScalarT* wb, const ScalarT* ws, ScalarT* f)
  {
    using Rows    = SexsPtiSteadyStateEquations;
    using Inputs  = SexsPtiSignalInputs;
    using Outputs = SexsPtiSignalOutputs;

    const auto voltage                      = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
    f[static_cast<size_t>(Rows::REFERENCE)] = ws[static_cast<size_t>(Inputs::vref)] - referenceVoltage(voltage, y[static_cast<size_t>(Outputs::efd)], ws[static_cast<size_t>(Inputs::vs)], ws[static_cast<size_t>(Inputs::vuel)], ws[static_cast<size_t>(Inputs::voel)]);
    return 0;
  }
} // namespace GridKit::PhasorDynamics::Exciter

namespace GridKit::PhasorDynamics
{
  void bindSteadyState(SteadyStateLayout& layout, Exciter::SexsPti<double, size_t>& model, const Exciter::SexsPtiData<double, size_t>& data)
  {
    using Rows    = Exciter::SexsPtiSteadyStateEquations;
    using Inputs  = Exciter::SexsPtiSignalInputs;
    using Outputs = Exciter::SexsPtiSignalOutputs;

    if (const auto checks = model.verifyParameters(); !checks.passed())
      throw std::invalid_argument(data.label() + ": " + checks.errors().front());

    layout.requireConnection(data, Outputs::efd);
    layout.fixWhenDisconnected(data, Inputs::vs);
    layout.fixWhenDisconnected(data, Inputs::vuel);
    layout.fixWhenDisconnected(data, Inputs::voel);
    layout.component<Rows>(model);
    layout.check("field voltage outside [Efdmin, Efdmax]");
  }
} // namespace GridKit::PhasorDynamics
