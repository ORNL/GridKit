#include <GridKit/Model/PhasorDynamics/SteadyState/SteadyStateEnzyme.hpp>

#include "Ieeet1Impl.hpp"

namespace GridKit::PhasorDynamics::Exciter
{
  template <typename scalar_type, typename index_type>
  bool Ieeet1<scalar_type, index_type>::validSteadyState(const ScalarT* y, const ScalarT*, const ScalarT* ws) const
  {
    const auto multiplier = 1.0 + Ispdlim_ * ws[static_cast<size_t>(Ieeet1SignalInputs::speed)];
    return multiplier != 0.0 && (Ke_ != 0.0 || y[static_cast<size_t>(Ieeet1SignalOutputs::efd)] != 0.0);
  }

  template <typename scalar_type, typename index_type>
  __attribute__((always_inline)) inline int Ieeet1<scalar_type, index_type>::evaluateSteadyStateResidual(
      const ScalarT* y, const ScalarT*, const ScalarT* wb, const ScalarT* ws, ScalarT* f)
  {
    using Rows    = Ieeet1SteadyStateEquations;
    using Inputs  = Ieeet1SignalInputs;
    using Outputs = Ieeet1SignalOutputs;

    const auto voltage                      = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
    const auto field                        = y[static_cast<size_t>(Outputs::efd)] / (1.0 + Ispdlim_ * ws[static_cast<size_t>(Inputs::speed)]);
    const auto regulator                    = Ke_ == 0.0 ? Vrmax_ / 10.0 : Ke_ * field + SB_ * Math::qramp(field - SA_);
    f[static_cast<size_t>(Rows::REFERENCE)] = ws[static_cast<size_t>(Inputs::vref)] - voltage - regulator / Ka_ + ws[static_cast<size_t>(Inputs::vs)] + ws[static_cast<size_t>(Inputs::vuel)] + ws[static_cast<size_t>(Inputs::voel)];
    return 0;
  }
} // namespace GridKit::PhasorDynamics::Exciter

namespace GridKit::PhasorDynamics
{
  void bindSteadyState(SteadyStateLayout& layout, Exciter::Ieeet1<double, size_t>& model, const Exciter::Ieeet1Data<double, size_t>& data)
  {
    using Rows    = Exciter::Ieeet1SteadyStateEquations;
    using Inputs  = Exciter::Ieeet1SignalInputs;
    using Outputs = Exciter::Ieeet1SignalOutputs;

    layout.requireConnection(data, Outputs::efd);
    layout.fixWhenDisconnected(data, Inputs::speed);
    layout.fixWhenDisconnected(data, Inputs::vs);
    layout.fixWhenDisconnected(data, Inputs::vuel);
    layout.fixWhenDisconnected(data, Inputs::voel);
    layout.component<Rows>(model);
  }
} // namespace GridKit::PhasorDynamics
