#include <GridKit/Model/PhasorDynamics/Exciter/SEXS-PTI/SexsPti.hpp>
#include <GridKit/Model/PhasorDynamics/SteadyState/SteadyState.hpp>

namespace GridKit::PhasorDynamics
{
  void addSteadyState(SteadyState& flow, const Exciter::SexsPtiData<double, size_t>& data, const std::array<std::optional<size_t>, 1>& buses)
  {
    using Inputs       = Exciter::SexsPtiSignalInputs;
    using Outputs      = Exciter::SexsPtiSignalOutputs;
    using InitialValue = Exciter::SexsPtiInitialValues;

    const auto& id = data.disambiguation_string;
    if (!buses.front() || !data.signal_outputs.contains(Outputs::efd))
    {
      throw std::invalid_argument(id + ": terminal bus and efd output must be connected");
    }
    const auto exciter = std::make_shared<Exciter::SexsPti<double, size_t>>(nullptr, data);
    if (const auto checks = exciter->verifyParameters(); !checks.passed())
    {
      throw std::invalid_argument(id + ": " + checks.errors().front());
    }
    const Model::InitialValueReader state(data, "SexsPti");
    auto                            input = [&](Inputs port, InitialValue key)
    {
      const auto index = flow.field(id, port);
      if (!data.signal_inputs.contains(port))
      {
        flow.fix(index, state.readReal(key).value_or(0.0));
      }
      return index;
    };
    const auto vs   = input(Inputs::vs, InitialValue::vs);
    const auto vuel = input(Inputs::vuel, InitialValue::vuel);
    const auto voel = input(Inputs::voel, InitialValue::voel);
    const auto efd  = flow.field(id, Outputs::efd);
    flow.equation(id + ".vref", [exciter](double vref, double vr, double vi, double field, double stabilizer, double uel, double oel)
                  { return vref - exciter->referenceVoltage(std::hypot(vr, vi), field, stabilizer, uel, oel); },
                  flow.field(id, Inputs::vref),
                  flow.bus(*buses.front(), BusInitialValues::Vr),
                  flow.bus(*buses.front(), BusInitialValues::Vi),
                  efd,
                  vs,
                  vuel,
                  voel);
    flow.check(id + ": field voltage outside [Efdmin, Efdmax]", [=](SteadyState::Values x)
               { return exciter->validFieldVoltage(x[efd]); });
  }
} // namespace GridKit::PhasorDynamics
