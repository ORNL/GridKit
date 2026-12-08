#include <GridKit/Model/PhasorDynamics/Load/LoadZ/LoadZ.hpp>
#include <GridKit/Model/PhasorDynamics/SteadyState/SteadyState.hpp>

namespace GridKit::PhasorDynamics
{
  void addSteadyState(SteadyState& flow, const LoadZData<double, size_t>& data, const std::array<std::optional<size_t>, 1>& buses)
  {
    const auto& id = data.disambiguation_string;
    if (!buses.front())
    {
      throw std::invalid_argument(id + ": load terminal bus is required");
    }
    const Model::InitialValueReader state(data, "LoadZ");
    if (!state.readBool(LoadZInitialValues::in_service).value_or(true))
    {
      throw std::invalid_argument(id + ": offline LoadZ is unsupported by dynamic initialization");
    }
    const auto t    = flow.terminal(*buses.front(), id, "ir", "ii");
    const auto load = std::make_shared<LoadZ<double, size_t>>(nullptr, data);
    flow.equation(id + ".ir", [load](double ir, double vr, double vi)
                  { return ir - load->terminalCurrent(vr, vi)[0]; },
                  t.ir,
                  t.vr,
                  t.vi);
    flow.equation(id + ".ii", [load](double ii, double vr, double vi)
                  { return ii - load->terminalCurrent(vr, vi)[1]; },
                  t.ii,
                  t.vr,
                  t.vi);
  }
} // namespace GridKit::PhasorDynamics
