/**
 * @file Initialization.cpp
 * @brief Complete initial state of a PhasorDynamics case from its slack voltage and load power.
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <exception>
#include <format>
#include <fstream>
#include <map>
#include <set>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

#include <IpIpoptApplication.hpp>
#include <nlohmann/json.hpp>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/OptimalPowerFlow/SystemModel.hpp>
#include <GridKit/Model/OptimalPowerFlow/SystemModelDataJSONParser.hpp>
#include <GridKit/Solver/Optimization/IpoptInterface.hpp>
#include <GridKit/Utilities/CliArgs/CliArgs.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace OPF = GridKit::OptimalPowerFlow;

using GridKit::Utilities::ArgType;
using GridKit::Utilities::CliArgs;
using Log = GridKit::Utilities::Logger;

namespace
{
  using OPF::PhasorSteadyState::GenrouBuses;
  using OPF::PhasorSteadyState::GenrouParameters;
  using OPF::PhasorSteadyState::GenrouSignalInputs;
  using OPF::PhasorSteadyState::GenrouSignalOutputs;
  using SystemT = OPF::SystemModel<double, size_t>;
  using json    = nlohmann::json;

  struct Voltage
  {
    double Vr;
    double Vi;
  };

  struct Signals
  {
    std::map<GenrouSignalInputs, double>  inputs;
    std::map<GenrouSignalOutputs, double> outputs;
  };

  /// The case and the values that the input state gives
  struct InitializationData
  {
    OPF::SystemModelData<>         system;
    std::map<size_t, Voltage>      voltage;
    std::map<std::string, Signals> signals;
  };

  InitializationData readCase(std::istream& case_file, std::istream& state_file)
  {
    const auto network = json::parse(case_file);
    const auto state   = json::parse(state_file);

    if (network.contains("subsystems") && !network.at("subsystems").empty())
    {
      throw std::invalid_argument("Initialization does not support subsystems");
    }

    InitializationData data;
    auto&              system = data.system;
    network.at("params").at("va_base").get_to(system.va_base);

    const auto& buses = state.at("buses");
    for (const auto& entry : network.at("buses"))
    {
      if (entry.at("class") != "Bus")
      {
        throw std::invalid_argument(std::format("No steady-state model for {}", entry.at("class").get<std::string>()));
      }

      auto& bus = system.bus.emplace_back();
      entry.at("number").get_to(bus.number);
      const auto number = std::to_string(bus.number);
      if (buses.contains(number))
      {
        const auto&   v = buses.at(number);
        const Voltage voltage{v.at("Vr").get<double>(), v.at("Vi").get<double>()};
        if (voltage.Vr == 0.0 && voltage.Vi == 0.0)
        {
          throw std::invalid_argument(std::format("Bus {}: the specified voltage cannot be zero", number));
        }
        data.voltage.emplace(bus.number, voltage);
      }
    }
    if (data.voltage.empty())
    {
      throw std::invalid_argument("The state needs the voltage of at least one bus");
    }

    const auto& devices = state.at("devices");
    for (const auto& entry : network.at("devices"))
    {
      const auto kind       = entry.at("class").get<std::string>();
      const auto id         = entry.at("id").get<std::string>();
      const auto values     = devices.value(id, json::object());
      const bool in_service = values.value("in_service", true);

      if (kind == "Branch")
      {
        if (!in_service)
        {
          throw std::invalid_argument(id + ": PhasorDynamics does not apply in_service=false to branches at initialization");
        }
        auto& branch = system.branch.emplace_back();
        entry.get_to(branch);
        branch.parameters[OPF::BranchParameters::tap]        = values.value("tap", 1.0);
        branch.parameters[OPF::BranchParameters::phase]      = values.value("phase", 0.0);
        branch.parameters[OPF::BranchParameters::in_service] = in_service;
      }
      else if (kind == "LoadZIP")
      {
        // At the initial voltage, the specified injection is the negative of the demand.
        if (!values.contains("p") || !values.contains("q"))
        {
          throw std::invalid_argument(std::format("{}: initial p and q are required", id));
        }
        auto& load = system.load.emplace_back();
        load.id    = id;
        entry.at("ports").at("bus").get_to(load.buses[OPF::LoadBuses::bus]);
        load.parameters[OPF::LoadParameters::P]          = -values.at("p").get<double>();
        load.parameters[OPF::LoadParameters::Q]          = -values.at("q").get<double>();
        load.parameters[OPF::LoadParameters::in_service] = in_service;
      }
      else if (kind == "Genrou")
      {
        auto& machine = system.genrou.emplace_back();
        machine.id    = id;
        // Only the dynamic model uses these parameters.
        constexpr std::array dynamic_parameters{"H", "D", "Tdop", "Tdopp", "Tqop", "Tqopp", "Xdp", "Xqp"};
        for (const auto& [key, value] : entry.at("params").items())
        {
          if (std::ranges::find(dynamic_parameters, key) == dynamic_parameters.end())
          {
            machine.parameters[OPF::enumKey<GenrouParameters>(key, "parameter", id)] = value.get<double>();
          }
        }
        machine.parameters[GenrouParameters::in_service] = in_service;

        OPF::readPorts(entry.at("ports"), machine);
        for (const auto& [key, value] : values.items())
        {
          if (const auto output = GridKit::Utilities::enum_cast<GenrouSignalOutputs>(key))
          {
            value.get_to(data.signals[id].outputs[*output]);
          }
          else if (key != "in_service")
          {
            value.get_to(data.signals[id].inputs[OPF::enumKey<GenrouSignalInputs>(key, "signal", id)]);
          }
        }
      }
      else
      {
        throw std::invalid_argument(std::format("{}: no steady-state model for {}", id, kind));
      }
    }
    return data;
  }

  void fixVariables(const InitializationData& data, SystemT& model)
  {
    std::map<size_t, std::vector<size_t>> neighbors;
    for (const auto& branch : data.system.branch)
    {
      const auto a = branch.buses.at(OPF::BranchBuses::bus1);
      const auto b = branch.buses.at(OPF::BranchBuses::bus2);
      neighbors[a].push_back(b);
      neighbors[b].push_back(a);
    }

    std::map<size_t, std::vector<std::string>> machines;
    for (const auto& machine : data.system.genrou)
    {
      const GridKit::Model::ParameterReader settings(machine, "Genrou");
      if (settings.readBool(GenrouParameters::in_service).value_or(true))
      {
        machines[machine.buses.at(GenrouBuses::bus)].push_back(machine.id);
      }
    }

    std::set<size_t> visited;
    for (const auto& bus : data.system.bus)
    {
      if (!visited.insert(bus.number).second)
      {
        continue;
      }
      std::vector<size_t> island{bus.number};
      size_t              references = 0;
      size_t              generators = 0;
      for (size_t i = 0; i < island.size(); ++i)
      {
        const auto number = island[i];
        for (const auto neighbor : neighbors[number])
        {
          if (visited.insert(neighbor).second)
          {
            island.push_back(neighbor);
          }
        }
        generators += machines[number].size();
        if (const auto v = data.voltage.find(number); v != data.voltage.end())
        {
          model.getBus(number)->fixVariable(static_cast<size_t>(OPF::BusInternalVariables::VR), v->second.Vr);
          model.getBus(number)->fixVariable(static_cast<size_t>(OPF::BusInternalVariables::VI), v->second.Vi);
          ++references;
        }
      }
      if (references == 0)
      {
        throw std::invalid_argument(std::format("Island containing bus {} needs a specified voltage", bus.number));
      }

      // Each online machine adds P and Q. Each fixed voltage determines two of these unknowns.
      // Check any remaining specifications against the solution instead of adding redundant equations.
      size_t free = 0;
      if (generators > references)
      {
        free = 2 * (generators - references);
      }
      for (const auto number : island)
      {
        for (const auto& id : machines[number])
        {
          if (const auto known = data.signals.find(id); known != data.signals.end())
          {
            for (const auto& [input, value] : known->second.inputs)
            {
              if (free > 0)
              {
                model.fixVariable(model.getGenrou(id)->signal(input).variableIndex(), value);
                --free;
              }
            }
          }
        }
      }
    }
  }

  void checkSignals(const InitializationData& data, SystemT& model, double tolerance)
  {
    const std::span<const double> x(model.x().getData(), model.size());

    const auto check = [&](const std::string& id, const auto& ports)
    {
      for (const auto& [port, value] : ports)
      {
        const auto actual = model.getGenrou(id)->signal(port).read(x, {});
        if (!std::isfinite(actual) || std::abs(actual - value) > tolerance)
        {
          throw std::invalid_argument(std::format("{}: specified {} is {}, steady state requires {}",
                                                  id,
                                                  GridKit::Utilities::enum_name(port),
                                                  value,
                                                  actual));
        }
      }
    };
    for (const auto& [id, signals] : data.signals)
    {
      check(id, signals.inputs);
      check(id, signals.outputs);
    }
  }

  void writeState(std::ostream& stream, const OPF::SystemModelData<>& data, SystemT& model)
  {
    if (model.evaluateConstraints() != 0)
    {
      throw std::runtime_error("Could not evaluate terminal power");
    }

    nlohmann::ordered_json state;
    state["header"] = {{"format_version", 0.2}, {"format_revision", 0}};
    auto& buses     = state["buses"];
    for (const auto& bus : data.bus)
    {
      const auto* solution              = model.getBus(bus.number);
      buses[std::to_string(bus.number)] = {{"Vr", solution->Vr()}, {"Vi", solution->Vi()}};
    }

    auto& devices = state["devices"];
    for (const auto& branch : data.branch)
    {
      const GridKit::Model::ParameterReader settings(branch, "Branch");
      devices[branch.id] = {{"tap", settings.readReal(OPF::BranchParameters::tap).value_or(1.0)},
                            {"phase", settings.readReal(OPF::BranchParameters::phase).value_or(0.0)},
                            {"in_service", settings.readBool(OPF::BranchParameters::in_service).value_or(true)}};
    }

    const auto write_current = [&]<typename DataT>(const DataT& device, const auto* solution)
    {
      using Parameters = typename DataT::Parameters;
      const GridKit::Model::ParameterReader settings(device, device.id.c_str());
      const auto*                           bus = model.getBus(device.buses.at(DataT::Buses::bus));
      const auto [ir, ii]                       = bus->current(solution->P(), solution->Q());
      devices[device.id]                        = {{"ir", ir}, {"ii", ii}, {"in_service", settings.readBool(Parameters::in_service).value_or(true)}};
    };
    for (const auto& load : data.load)
    {
      write_current(load, model.getLoad(load.id));
    }
    const std::span<const double> x(model.x().getData(), model.size());
    for (const auto& machine : data.genrou)
    {
      const auto* solution = model.getGenrou(machine.id);
      write_current(machine, solution);

      auto& entry = devices[machine.id];
      for (const auto input : GridKit::Utilities::enum_values<GenrouSignalInputs>())
      {
        entry[std::string(GridKit::Utilities::enum_name(input))] = solution->signal(input).read(x, {});
      }
      for (const auto output : GridKit::Utilities::enum_values<GenrouSignalOutputs>())
      {
        entry[std::string(GridKit::Utilities::enum_name(output))] = solution->signal(output).read(x, {});
      }
    }

    stream << state.dump(4) << '\n';
    if (!stream)
    {
      throw std::runtime_error("Could not write the state file");
    }
  }
} // namespace

int runApplication(int argc, const char* argv[])
{
  CliArgs args{{.name = {"--case-file", "-c"}, .help = "PhasorDynamics case file", .required = true},
               {.name     = {"--state-file", "-s"},
                .help     = "Input state with the slack voltage and load power",
                .required = true},
               {.name     = {"--output-state-file", "-o"},
                .help     = "Complete PhasorDynamics state file to write",
                .required = true},
               {.name     = {"--voltage-min"},
                .help     = "Lower voltage limit of each bus not in the state file [p.u.]",
                .type     = ArgType::Real,
                .defaults = 0.9},
               {.name     = {"--voltage-max"},
                .help     = "Upper voltage limit of each bus not in the state file [p.u.]",
                .type     = ArgType::Real,
                .defaults = 1.1}};
  args.parseArgs(argc, argv);

  std::ifstream case_file(args["case-file"]());
  std::ifstream state_file(args["state-file"]());
  if (!case_file || !state_file)
  {
    Log::error() << "Could not open the case or input state file\n";
    return 1;
  }

  auto data = readCase(case_file, state_file);
  for (auto& bus : data.system.bus)
  {
    if (!data.voltage.contains(bus.number))
    {
      bus.parameters[OPF::BusParameters::Vmin] = args["voltage-min"].as<double>();
      bus.parameters[OPF::BusParameters::Vmax] = args["voltage-max"].as<double>();
    }
  }

  SystemT model(data.system);
  if (model.allocate() != 0 || model.initialize() != 0)
  {
    return 1;
  }
  fixVariables(data, model);

  // Unrelaxed bounds keep the solution inside every limit
  Ipopt::SmartPtr<Ipopt::IpoptApplication> app = IpoptApplicationFactory();
  if (!app->Options()->SetNumericValue("bound_relax_factor", 0.0)
      || app->Initialize() != Ipopt::Solve_Succeeded)
  {
    return 1;
  }

  Ipopt::SmartPtr<Ipopt::TNLP> problem = new AnalysisManager::SteadyState::IpoptInterface<double, size_t>(&model);
  if (app->OptimizeTNLP(problem) != Ipopt::Solve_Succeeded)
  {
    Log::error() << "Ipopt did not find a steady state\n";
    return 1;
  }

  double tolerance;
  app->Options()->GetNumericValue("constr_viol_tol", tolerance, "");
  checkSignals(data, model, tolerance);

  std::ofstream output(args["output-state-file"]());
  writeState(output, data.system, model);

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
