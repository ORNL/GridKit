#include <GridKit/Model/PhasorDynamics/SteadyState/SteadyStateEnzyme.hpp>

#include "HygovImpl.hpp"

namespace GridKit::PhasorDynamics::Governor
{
  template <typename scalar_type, typename index_type>
  bool Hygov<scalar_type, index_type>::validSteadyState(const ScalarT* y, const ScalarT*, const ScalarT*) const
  {
    const auto power = this->toComponentBase(y[static_cast<size_t>(HygovSignalOutputs::pmech)]);
    return power + INITIALIZATION_TOLERANCE >= initialMechanicalPower(Gv_[0], Hdam_);
  }

  template <typename scalar_type, typename index_type>
  __attribute__((always_inline)) inline int Hygov<scalar_type, index_type>::evaluateSteadyStateResidual(
      const ScalarT* y, const ScalarT*, const ScalarT*, const ScalarT* ws, ScalarT* f)
  {
    using Rows    = HygovSteadyStateEquations;
    using Inputs  = HygovSignalInputs;
    using Outputs = HygovSignalOutputs;

    const auto power  = this->toComponentBase(y[static_cast<size_t>(Outputs::pmech)]);
    const auto demand = this->toComponentBase(ws[static_cast<size_t>(Inputs::pref)] + ws[static_cast<size_t>(Inputs::paux)])
                        - Math::deadband1(ws[static_cast<size_t>(Inputs::speed)], -db1_, db1_);
    if (Rperm_ == ZERO<RealT>)
    {
      f[static_cast<size_t>(Rows::GATE)] = demand;
    }
    else
    {
      const auto gate                    = demand / Rperm_;
      f[static_cast<size_t>(Rows::GATE)] = power > initialMechanicalPower(Gv_[5], Hdam_)
                                               ? gate - Gv_[5]
                                               : initialMechanicalPower(gate, Hdam_) - power;
    }
    return 0;
  }
} // namespace GridKit::PhasorDynamics::Governor

namespace GridKit::PhasorDynamics
{
  void bindSteadyState(SteadyStateLayout& layout, Governor::Hygov<double, size_t>& model, const Governor::HygovData<double, size_t>& data)
  {
    using Rows    = Governor::HygovSteadyStateEquations;
    using Inputs  = Governor::HygovSignalInputs;
    using Outputs = Governor::HygovSignalOutputs;

    layout.requireConnection(data, Outputs::pmech);
    layout.fix(layout.field(Inputs::speed), 0.0);
    layout.fixWhenDisconnected(data, Inputs::paux);
    layout.component<Rows>(model);
  }
} // namespace GridKit::PhasorDynamics
