#include <GridKit/Model/PhasorDynamics/SteadyState/SteadyState.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENROU/Genrou.hpp>

namespace GridKit::PhasorDynamics
{
  void addSteadyState(SteadyState& flow, const GenrouData<double, size_t>& data, const std::array<std::optional<size_t>, 1>& buses)
  {
    const auto&                     id = data.disambiguation_string;
    const Model::InitialValueReader state(data, "Genrou");
    if (!state.readBool(GenrouInitialValues::in_service).value_or(true))
    {
      throw std::invalid_argument(id + ": offline GENROU is unsupported by dynamic initialization");
    }
    const auto machine = std::make_shared<Genrou<double, size_t>>(nullptr, data);
    machine->setSystemBase(flow.frequencyBase(), flow.powerBase());
    if (!buses.front())
    {
      throw std::invalid_argument(id + ": generator terminal bus is required");
    }
    const auto t = flow.terminal(*buses.front(), id, "ir", "ii");
    flow.setPowerTerminal(id, t);

    flow.equation(id + ".field", [machine](double efd, double vr, double vi, double ir, double ii)
                  { return efd - machine->equilibrium(vr, vi, ir, ii).efd; },
                  flow.field(id, GenrouSignalInputs::efd),
                  t.vr,
                  t.vi,
                  t.ir,
                  t.ii);
    flow.equation(id + ".mechanical", [machine](double pmech, double vr, double vi, double ir, double ii)
                  { return pmech - machine->equilibrium(vr, vi, ir, ii).pmech; },
                  flow.field(id, GenrouSignalInputs::pmech),
                  t.vr,
                  t.vi,
                  t.ir,
                  t.ii);
    flow.equation(id + ".speed", [](double speed)
                  { return speed; },
                  flow.field(id, GenrouSignalOutputs::speed));
  }
} // namespace GridKit::PhasorDynamics
