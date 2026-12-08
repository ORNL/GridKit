#include <GridKit/Model/PhasorDynamics/SteadyState/SteadyStateEnzyme.hpp>

#include "BranchImpl.hpp"

namespace GridKit::PhasorDynamics
{
  template <typename scalar_type, typename index_type>
  __attribute__((always_inline)) inline int Branch<scalar_type, index_type>::evaluateSteadyStateResidual(
      const ScalarT* y, const ScalarT* yp, const ScalarT* wb, const ScalarT* ws, ScalarT* f)
  {
    using Rows = BranchSteadyStateEquations;

    ScalarT current[4];
    evaluateBusResidual(y, yp, wb, ws, current);
    f[static_cast<size_t>(Rows::IR1)] = y[0] - current[0];
    f[static_cast<size_t>(Rows::II1)] = y[1] - current[1];
    f[static_cast<size_t>(Rows::IR2)] = y[2] - current[2];
    f[static_cast<size_t>(Rows::II2)] = y[3] - current[3];
    return 0;
  }

  template <typename scalar_type, typename index_type>
  bool Branch<scalar_type, index_type>::validSteadyState(const ScalarT*, const ScalarT*, const ScalarT* ws) const
  {
    const auto tap = ws[static_cast<size_t>(BranchSignalInputs::tap)];
    return in_service_ == ZERO<RealT> || (std::isfinite(tap) && tap > 0 && std::isfinite(ws[static_cast<size_t>(BranchSignalInputs::phase)]));
  }

  void bindSteadyState(SteadyStateLayout& layout, Branch<double, size_t>& model, const BranchData<double, size_t>& data)
  {
    using Rows   = BranchSteadyStateEquations;
    using Inputs = BranchSignalInputs;

    if (const auto checks = model.verifyParameters(); !checks.passed())
      throw std::invalid_argument(data.label() + ": " + checks.errors().front());

    const auto                      from = layout.terminal(0, "ir1", "ii1");
    const auto                      to   = layout.terminal(1, "ir2", "ii2");
    const Model::InitialValueReader state(data, "Branch");
    const bool                      online = state.readBool(BranchInitialValues::in_service).value_or(true);
    layout.guess(layout.field(Inputs::tap), state.readReal(BranchInitialValues::tap).value_or(1.0));
    layout.fixWhenDisconnected(data, Inputs::tap, 1.0);
    layout.fixWhenDisconnected(data, Inputs::phase, 0.0);
    if (online)
      layout.connectBuses();
    SteadyStateLayout::Indices              currents{from.ir, from.ii, to.ir, to.ii};
    std::vector<SteadyStateLayout::Indices> dependencies;
    for (auto current : currents)
    {
      dependencies.push_back({current});
      if (online)
        dependencies.back().insert(dependencies.back().end(), {from.vr, from.vi, to.vr, to.vi, layout.field(Inputs::tap), layout.field(Inputs::phase)});
    }
    layout.component<Rows>(model, std::move(currents), std::move(dependencies));
    layout.check("online branch requires positive finite tap and finite phase");
  }
} // namespace GridKit::PhasorDynamics
