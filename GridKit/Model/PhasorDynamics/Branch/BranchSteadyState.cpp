#include <GridKit/Model/PhasorDynamics/Branch/Branch.hpp>
#include <GridKit/Model/PhasorDynamics/SteadyState/SteadyState.hpp>

namespace GridKit::PhasorDynamics
{
  void addSteadyState(SteadyState& flow, const BranchData<double, size_t>& data, const std::array<std::optional<size_t>, 2>& buses)
  {
    const auto& id = data.disambiguation_string;
    if (!buses[0] || !buses[1])
    {
      throw std::invalid_argument(id + ": both branch terminals are required");
    }
    const auto from   = flow.terminal(*buses[0], id, "ir1", "ii1");
    const auto to     = flow.terminal(*buses[1], id, "ir2", "ii2");
    const auto branch = std::make_shared<Branch<double, size_t>>(nullptr, nullptr, data);
    if (const auto checks = branch->verifyParameters(); !checks.passed())
    {
      throw std::invalid_argument(id + ": " + checks.errors().front());
    }
    const Model::InitialValueReader state(data, "Branch");
    const std::array                currents{from.ir, from.ii, to.ir, to.ii};
    if (!state.readBool(BranchInitialValues::in_service).value_or(true))
    {
      for (auto current : currents)
      {
        flow.fix(current, 0.0);
      }
      return;
    }
    flow.connectBuses(*buses[0], *buses[1]);
    const std::array names{"ir1", "ii1", "ir2", "ii2"};
    for (size_t i = 0; i < currents.size(); ++i)
    {
      flow.equation(id + "." + names[i], [branch, i](double current, double vr1, double vi1, double vr2, double vi2)
                    { return current - branch->terminalCurrents(vr1, vi1, vr2, vi2)[i]; },
                    currents[i],
                    from.vr,
                    from.vi,
                    to.vr,
                    to.vi);
    }
  }
} // namespace GridKit::PhasorDynamics
