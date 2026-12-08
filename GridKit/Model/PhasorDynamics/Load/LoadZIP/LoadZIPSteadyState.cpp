#include <GridKit/Model/PhasorDynamics/Load/LoadZIP/LoadZIP.hpp>
#include <GridKit/Model/PhasorDynamics/SteadyState/SteadyState.hpp>

namespace GridKit::PhasorDynamics
{
  void addSteadyState(SteadyState& flow, const LoadZIPData<double, size_t>& data, const std::array<std::optional<size_t>, 1>& buses)
  {
    const auto& id = data.disambiguation_string;
    if (!buses.front())
    {
      throw std::invalid_argument(id + ": load terminal bus is required");
    }
    const auto t = flow.terminal(*buses.front(), id, "ir", "ii");
    // The dynamic ZIP load takes the solved voltage as its nominal voltage.
    // Its terminal injection at that voltage is specified by the study.
    flow.setPowerTerminal(id, t);
    flow.check(id + ": nominal voltage must be positive", [t](SteadyState::Values x)
               { return std::hypot(x[t.vr], x[t.vi]) > 0.0; });
    const Model::InitialValueReader state(data, "LoadZIP");
    if (!state.readBool(LoadZIPInitialValues::in_service).value_or(true))
    {
      flow.fix(t.ir, 0.0);
      flow.fix(t.ii, 0.0);
    }
  }
} // namespace GridKit::PhasorDynamics
