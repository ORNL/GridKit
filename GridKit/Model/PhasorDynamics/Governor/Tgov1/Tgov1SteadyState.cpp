#include <GridKit/Model/PhasorDynamics/Governor/Tgov1/Tgov1.hpp>
#include <GridKit/Model/PhasorDynamics/SteadyState/SteadyState.hpp>

namespace GridKit::PhasorDynamics
{
  void addSteadyState(SteadyState& flow, const Governor::Tgov1Data<double, size_t>& data, const std::array<std::optional<size_t>, 0>&)
  {
    using Inputs  = Governor::Tgov1SignalInputs;
    using Outputs = Governor::Tgov1SignalOutputs;

    const auto& id = data.disambiguation_string;
    if (!data.signal_outputs.contains(Outputs::pmech))
    {
      throw std::invalid_argument(id + ": pmech output must be connected");
    }
    const auto governor = std::make_shared<Governor::Tgov1<double, size_t>>(data);
    governor->setSystemBase(flow.frequencyBase(), flow.powerBase());
    if (const auto checks = governor->verifyParameters(); !checks.passed())
    {
      throw std::invalid_argument(id + ": " + checks.errors().front());
    }
    const auto speed = flow.field(id, Inputs::speed);
    const auto pmech = flow.field(id, Outputs::pmech);
    if (!data.signal_inputs.contains(Inputs::speed))
    {
      const Model::InitialValueReader state(data, "Tgov1");
      flow.fix(speed, state.readReal(Governor::Tgov1InitialValues::speed).value_or(0.0));
    }
    flow.equation(id + ".droop", [governor](double pref, double pm, double omega)
                  { return pref - governor->referencePower(governor->valvePosition(pm, omega), omega); },
                  flow.field(id, Inputs::pref),
                  pmech,
                  speed);
    flow.check(id + ": equilibrium valve position outside [Pvmin, Pvmax]",
               [=](SteadyState::Values x)
               { return governor->validValvePosition(governor->valvePosition(x[pmech], x[speed])); });
  }
} // namespace GridKit::PhasorDynamics
