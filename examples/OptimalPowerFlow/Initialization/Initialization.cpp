/**
 * @file Initialization.cpp
 * @brief Complete steady state of a PhasorDynamics case from the values that a state file gives.
 */

#include <exception>
#include <fstream>
#include <string>
#include <type_traits>
#include <vector>

#include <IpIpoptApplication.hpp>
#include <nlohmann/json.hpp>

#include <GridKit/Constants.hpp>
#include <GridKit/Model/PhasorDynamics/ComponentLibrary.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModel.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModelDataJSONParser.hpp>
#include <GridKit/Model/SteadyState.hpp>
#include <GridKit/Solver/Optimization/IpoptInterface.hpp>
#include <GridKit/Utilities/CliArgs/CliArgs.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace PD = GridKit::PhasorDynamics;

using GridKit::Utilities::CliArgs;
using GridKit::Utilities::enum_name;
using GridKit::Utilities::enum_values;
using nlohmann::json;
using Log = GridKit::Utilities::Logger;

using System     = PD::SystemModel<double, size_t>;
using SystemData = PD::SystemModelData<double, size_t>;

/// Entry of a state file that is a variable of the system
struct Entry
{
  json::json_pointer path;
  size_t             index; ///< Variable index
};

/// Bus voltages, terminal currents, and signals of the system
std::vector<Entry> stateEntries(System& system, const SystemData& data)
{
  std::vector<Entry> entries;

  const auto add = [&](const json::json_pointer& path, auto name, size_t index)
  {
    // An input that stays zero is not a variable
    if (index != GridKit::INVALID_INDEX<size_t>)
    {
      entries.push_back({path / std::string(enum_name(name)), index});
    }
  };

  for (const auto& bus : data.bus)
  {
    const auto  path    = json::json_pointer("/buses") / std::to_string(bus.bus_id);
    const auto& indices = system.getBus(bus.bus_id)->getVariableIndices();
    for (size_t i = 0; i < indices.size(); ++i)
    {
      add(path, static_cast<PD::BusInitialValues>(i), indices[i]);
    }
  }

  const auto add_device = [&]<typename DeviceT, typename DataT>(DeviceT& device, const json::json_pointer& path, std::type_identity<DataT>)
  {
    if constexpr (requires { DeviceT::InternalVariablesT::IR; })
    {
      using Variables = typename DeviceT::InternalVariablesT;
      add(path, DataT::InitialValues::ir, device.getVariableIndex(static_cast<size_t>(Variables::IR)));
      add(path, DataT::InitialValues::ii, device.getVariableIndex(static_cast<size_t>(Variables::II)));
    }

    if constexpr (requires { device.getPorts(); })
    {
      for (const auto input : enum_values<typename DataT::SignalInputs>())
      {
        add(path, input, device.getPorts().in[input].signalVariableIndex());
      }
      for (const auto output : enum_values<typename DataT::SignalOutputs>())
      {
        add(path, output, device.getPorts().out[output].signalVariableIndex());
      }
    }
  };

  const auto add_class = [&]<typename DeviceT>(std::type_identity<DeviceT>, auto data_type, const auto& manifest)
  {
    for (size_t i = 0; i < system.numComponents(); ++i)
    {
      if (auto* device = dynamic_cast<DeviceT*>(system.getComponent(i)); device != nullptr)
      {
        const auto id = system.getComponentLabel(i).substr(manifest.class_name.size() + 1);
        add_device(*device, json::json_pointer("/devices") / id, data_type);
      }
    }
  };
  PD::ComponentLibrary<double, size_t>::forEach(add_class);

  return entries;
}

int runApplication(int argc, const char* argv[])
{
  CliArgs args{{.name = {"--case-file", "-c"}, .help = "PhasorDynamics case file", .required = true},
               {.name     = {"--state-file", "-s"},
                .help     = "PhasorDynamics state file with the given values",
                .required = true},
               {.name     = {"--output-state-file", "-o"},
                .help     = "Complete PhasorDynamics state file to write",
                .required = true}};
  args.parseArgs(argc, argv);

  auto       data  = PD::parseSystemModelData(args["case-file"]());
  const json given = json::parse(std::ifstream(args["state-file"]()));

  // A bus voltage that is not given starts at one p.u. and zero angle
  json state = {{"devices", json::object()}};
  for (const auto& bus : data.bus)
  {
    state["buses"][std::to_string(bus.bus_id)] = {{"Vr", 1.0}, {"Vi", 0.0}};
  }
  state.merge_patch(given);
  PD::applyState(state, data);

  // The system writes no output files
  data.monitor_sink.clear();

  System                              system(data);
  GridKit::Model::SteadyState<System> steady_state(&system);
  if (steady_state.allocate() != 0 || steady_state.initialize() != 0)
  {
    return 1;
  }

  const auto entries = stateEntries(system, data);
  for (const auto& [path, index] : entries)
  {
    if (given.contains(path))
    {
      steady_state.hold(index, given.at(path).get<double>());
    }
  }

  Ipopt::SmartPtr<Ipopt::IpoptApplication> app = IpoptApplicationFactory();
  if (app->Initialize() != Ipopt::Solve_Succeeded)
  {
    return 1;
  }

  Ipopt::SmartPtr<Ipopt::TNLP> problem = new AnalysisManager::SteadyState::IpoptInterface<double, size_t>(&steady_state);
  if (app->OptimizeTNLP(problem) != Ipopt::Solve_Succeeded)
  {
    Log::error() << "Ipopt did not find a steady state\n";
    return 1;
  }

  // The solution completes the state
  for (const auto& [path, index] : entries)
  {
    state[path] = steady_state.x().getData()[index];
  }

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
