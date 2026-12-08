#include <GridKit/Model/PhasorDynamics/SteadyState/SteadyStateEnzyme.hpp>

#include "GastPtiImpl.hpp"

namespace GridKit::PhasorDynamics::Governor
{
  template <typename scalar_type, typename index_type>
  __attribute__((always_inline)) inline int GastPti<scalar_type, index_type>::evaluateSteadyStateResidual(
      const ScalarT* y, const ScalarT*, const ScalarT*, const ScalarT* ws, ScalarT* f)
  {
    using Rows    = GastPtiSteadyStateEquations;
    using Inputs  = GastPtiSignalInputs;
    using Outputs = GastPtiSignalOutputs;

    const auto speed                        = ws[static_cast<size_t>(Inputs::speed)];
    const auto flow                         = this->toComponentBase(y[static_cast<size_t>(Outputs::pmech)]) + Dturb_ * speed;
    const auto temperature                  = At_ + Kt_ * (At_ - flow);
    const auto demand                       = this->toComponentBase(ws[static_cast<size_t>(Inputs::pref)]) - speed / R_;
    const auto valve                        = (Vmin_ == Vmax_ && flow == Vmin_) ? demand : Math::min(demand, temperature);
    f[static_cast<size_t>(Rows::REFERENCE)] = this->toSystemBase(valve - flow);
    return 0;
  }
} // namespace GridKit::PhasorDynamics::Governor

namespace GridKit::PhasorDynamics
{
  void bindSteadyState(SteadyStateLayout& layout, Governor::GastPti<double, size_t>& model, const Governor::GastPtiData<double, size_t>& data)
  {
    using Rows    = Governor::GastPtiSteadyStateEquations;
    using Inputs  = Governor::GastPtiSignalInputs;
    using Outputs = Governor::GastPtiSignalOutputs;

    layout.requireConnection(data, Outputs::pmech);
    layout.fixWhenDisconnected(data, Inputs::speed);
    layout.component<Rows>(model);
  }
} // namespace GridKit::PhasorDynamics
