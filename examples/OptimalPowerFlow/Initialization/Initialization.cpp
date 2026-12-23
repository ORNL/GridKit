/**
 * @file Initialization.cpp
 * @brief Complete steady state of a PhasorDynamics case from the targets and limits that a state file gives.
 */

#include <exception>
#include <fstream>
#include <limits>
#include <memory>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include <IpIpoptApplication.hpp>
#include <nlohmann/json.hpp>

#include <GridKit/Constants.hpp>
#include <GridKit/Model/OptimalPowerFlow/Limit/Limit.hpp>
#include <GridKit/Model/OptimalPowerFlow/Quantity.hpp>
#include <GridKit/Model/OptimalPowerFlow/SystemModel.hpp>
#include <GridKit/Model/OptimalPowerFlow/Target/Target.hpp>
#include <GridKit/Model/PhasorDynamics/ComponentLibrary.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModel.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModelDataJSONParser.hpp>
#include <GridKit/Model/SteadyState.hpp>
#include <GridKit/Solver/Optimization/IpoptInterface.hpp>
#include <GridKit/Utilities/CliArgs/CliArgs.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace OPF = GridKit::OptimalPowerFlow;
namespace PD  = GridKit::PhasorDynamics;

using GridKit::Utilities::CliArgs;
using GridKit::Utilities::enum_name;
using GridKit::Utilities::enum_values;
using nlohmann::json;
using Log = GridKit::Utilities::Logger;

using System     = PD::SystemModel<double, size_t>;
using SystemData = PD::SystemModelData<double, size_t>;

using OptimalPowerFlow = OPF::SystemModel<double, size_t>;
using SteadyState      = GridKit::Model::SteadyState<System>;

/**
 * @brief Visit every value that a state file can name
 *
 * `visit` takes the quantity, its path in the file, and its first variable at each port.
 */
template <typename visitor_type>
void forEachValue(System& system, SystemData& data, visitor_type&& visit)
{
  const auto add_variable = [&](const json::json_pointer& path, auto name, size_t index)
  {
    // An input that stays zero is not a variable
    if (index != GridKit::INVALID_INDEX<size_t>)
    {
      visit(OPF::VariableValue{}, path / std::string(enum_name(name)), index);
    }
  };

  for (const auto& bus : data.bus)
  {
    // The voltage of an infinite bus is not a variable
    const auto& voltage = system.getBus(bus.bus_id)->getVariableIndices();
    if (!voltage.empty())
    {
      const auto path = json::json_pointer("/buses") / std::to_string(bus.bus_id);
      add_variable(path, PD::BusInitialValues::Vr, voltage[0]);
      add_variable(path, PD::BusInitialValues::Vi, voltage[1]);
      visit(OPF::VoltageMagnitude{}, path / "Vm", voltage[0]);
    }
  }

  const auto visit_class = [&]<typename DeviceT, typename DataT>(std::type_identity<DeviceT>, std::type_identity<DataT>, const auto&)
  {
    for (const auto& device_data : data.devices<DataT>())
    {
      auto&      device = dynamic_cast<DeviceT&>(*system.getComponent(device_data.label()));
      const auto path   = json::json_pointer("/devices") / device_data.disambiguation_string;

      // Machines, converters, and loads have a terminal current
      if constexpr (requires { DataT::MonitorableVariables::p; })
      {
        using Variables = typename DeviceT::InternalVariablesT;

        const size_t current = device.getVariableIndex(static_cast<size_t>(Variables::IR));
        // A current that is also a signal output is visited with the signals
        if constexpr (!requires { DataT::SignalOutputs::ir; })
        {
          add_variable(path, DataT::InitialValues::ir, current);
          add_variable(path, DataT::InitialValues::ii, device.getVariableIndex(static_cast<size_t>(Variables::II)));
        }

        const auto& voltage = system.getBus(device_data.buses.at(DataT::Buses::bus))->getVariableIndices();
        if (!voltage.empty())
        {
          visit(OPF::ActivePower{}, path / "p", voltage[0], current);
          visit(OPF::ReactivePower{}, path / "q", voltage[0], current);
        }
      }

      if constexpr (requires { device.getPorts(); })
      {
        for (const auto input : enum_values<typename DataT::SignalInputs>())
        {
          add_variable(path, input, device.getPorts().in[input].signalVariableIndex());
        }
        for (const auto output : enum_values<typename DataT::SignalOutputs>())
        {
          add_variable(path, output, device.getPorts().out[output].signalVariableIndex());
        }
      }
    }
  };
  PD::ComponentLibrary<double, size_t>::forEach(visit_class);
}

int runApplication(int argc, const char* argv[])
{
  CliArgs args{{.name = {"--case-file", "-c"}, .help = "PhasorDynamics case file", .required = true},
               {.name     = {"--state-file", "-s"},
                .help     = "PhasorDynamics state file with targets and limits",
                .required = true},
               {.name     = {"--output-state-file", "-o"},
                .help     = "Complete PhasorDynamics state file to write",
                .required = true}};
  args.parseArgs(argc, argv);

  auto       data   = PD::parseSystemModelData(args["case-file"]());
  const json given  = json::parse(std::ifstream(args["state-file"]()));
  const json limits = given.value("limits", json::object());

  // A bus voltage that is not given starts at one p.u. and zero angle
  json state = {{"devices", json::object()}};
  for (const auto& bus : data.bus)
  {
    state["buses"][std::to_string(bus.bus_id)] = {{"Vr", 1.0}, {"Vi", 0.0}};
  }
  state.merge_patch(given);
  state.erase("limits");
  PD::applyState(state, data);

  // The system writes no output files
  data.monitor_sink.clear();

  System system(data);
  system.setInputVariables();
  if (system.allocate() != 0)
  {
    return 1;
  }

  std::vector<std::unique_ptr<OPF::Component<double, size_t>>> components;
  components.push_back(std::make_unique<SteadyState>(&system));
  auto& steady_state = *components.front();

  const auto add = [&](auto component, auto... variables)
  {
    size_t port = 0;
    (component->connect(port++, steady_state, {variables, 0}), ...);
    components.push_back(std::move(component));
  };

  const auto add_terms = [&]<typename QuantityT>(QuantityT, const json::json_pointer& path, auto... variables)
  {
    constexpr double infinity = std::numeric_limits<double>::infinity();

    if (given.contains(path))
    {
      const OPF::TargetData<double> target{path.to_string(), given.at(path).get<double>()};
      add(std::make_unique<OPF::Target<double, size_t, QuantityT>>(target), variables...);
    }
    if (limits.contains(path))
    {
      const json&                  range = limits.at(path);
      const OPF::LimitData<double> limit{"/limits" + path.to_string(), range.value("min", -infinity), range.value("max", infinity)};
      add(std::make_unique<OPF::Limit<double, size_t, QuantityT>>(limit), variables...);
    }
  };
  forEachValue(system, data, add_terms);

  OptimalPowerFlow model(std::move(components));
  if (model.allocate() != 0 || model.initialize() != 0)
  {
    return 1;
  }

  Ipopt::SmartPtr<Ipopt::IpoptApplication> app = IpoptApplicationFactory();
  if (app->Initialize() != Ipopt::Solve_Succeeded)
  {
    return 1;
  }

  Ipopt::SmartPtr<Ipopt::TNLP> problem = new AnalysisManager::SteadyState::IpoptInterface<double, size_t>(&model);
  if (app->OptimizeTNLP(problem) != Ipopt::Solve_Succeeded)
  {
    Log::error() << "Ipopt did not find a steady state\n";
    return 1;
  }

  // The solution completes the state, and replaces each given value
  const auto write_value = [&]<typename QuantityT>(QuantityT, const json::json_pointer& path, auto... variables)
  {
    if (std::is_same_v<QuantityT, OPF::VariableValue> || given.contains(path))
    {
      const double*       x = steady_state.x().getData();
      std::vector<double> values;
      size_t              port = 0;
      (values.insert(values.end(), x + variables, x + variables + QuantityT::NUM_PORT_VARIABLES[port++]), ...);
      state[path] = QuantityT::evaluate(values.data());
    }
  };
  forEachValue(system, data, write_value);

  // The branch currents follow from the voltages
  for (const auto& branch : data.branch)
  {
    auto& bus1 = *system.getBus(branch.buses.at(PD::BranchBuses::bus1));
    auto& bus2 = *system.getBus(branch.buses.at(PD::BranchBuses::bus2));
    bus1.evaluateResidual();
    bus2.evaluateResidual();
    system.getBranch(branch.disambiguation_string)->evaluateResidual();
    state["devices"][branch.disambiguation_string].update(
        {{"ir1", bus1.Ir()}, {"ii1", bus1.Ii()}, {"ir2", bus2.Ir()}, {"ii2", bus2.Ii()}});
  }

  constexpr int indent{4};
  std::ofstream(args["output-state-file"]()) << state.dump(indent) << '\n';

  return 0;
}

int main(int argc, const char* argv[])
{
  try
  {
    return runApplication(argc, argv);
  }
  catch (const std::exception& error)
  {
    Log::error() << "Initialization failed: " << error.what() << '\n';
  }

  return 1;
}
