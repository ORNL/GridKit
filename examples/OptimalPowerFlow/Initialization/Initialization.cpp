/**
 * @file Initialization.cpp
 * @brief Complete initial state of a PhasorDynamics case from its slack voltage and load power.
 */

#include <cstddef>
#include <exception>
#include <format>
#include <fstream>
#include <map>
#include <span>
#include <stdexcept>
#include <string>
#include <variant>

#include <IpIpoptApplication.hpp>
#include <nlohmann/json.hpp>

#include <GridKit/Model/OptimalPowerFlow/Load/Load.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Machine/GENROU/Genrou.hpp>
#include <GridKit/Model/OptimalPowerFlow/SystemModel.hpp>
#include <GridKit/Model/OptimalPowerFlow/SystemModelDataJSONParser.hpp>
#include <GridKit/Solver/Optimization/IpoptInterface.hpp>
#include <GridKit/Utilities/CliArgs/CliArgs.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace OPF = GridKit::OptimalPowerFlow;

using GridKit::Utilities::ArgType;
using GridKit::Utilities::CliArgs;
using Log = GridKit::Utilities::Logger;

namespace
{
  using GridKit::Utilities::enum_name;
  using GridKit::Utilities::enum_values;
  using OPF::PhasorSteadyState::Genrou;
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

  /// The case and the values that the input state gives
  struct InitializationData
  {
    OPF::SystemModelData<>                                      system;
    std::map<size_t, Voltage>                                   voltage;
    std::map<std::string, std::map<GenrouSignalInputs, double>> signals;
  };

  /// Values of the entries that `EnumT` names
  template <typename EnumT>
  std::map<EnumT, double> readValues(const json& entries)
  {
    std::map<EnumT, double> values;
    for (const auto name : enum_values<EnumT>())
    {
      const std::string key(enum_name(name));
      if (entries.contains(key))
      {
        entries.at(key).get_to(values[name]);
      }
    }
    return values;
  }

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
        const auto& v = buses.at(number);
        data.voltage.emplace(bus.number, Voltage{v.at("Vr").get<double>(), v.at("Vi").get<double>()});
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
        branch.parameters[OPF::BranchParameters::tap]   = values.value("tap", 1.0);
        branch.parameters[OPF::BranchParameters::phase] = values.value("phase", 0.0);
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
        OPF::readPorts(entry.at("ports"), load);
        load.parameters[OPF::LoadParameters::P]          = -values.at("p").get<double>();
        load.parameters[OPF::LoadParameters::Q]          = -values.at("q").get<double>();
        load.parameters[OPF::LoadParameters::in_service] = in_service;
      }
      else if (kind == "Genrou")
      {
        auto& machine = system.genrou.emplace_back();
        machine.id    = id;
        OPF::readPorts(entry.at("ports"), machine);
        for (const auto& [parameter, value] : readValues<GenrouParameters>(entry.at("params")))
        {
          machine.parameters[parameter] = value;
        }
        machine.parameters[GenrouParameters::in_service] = in_service;
        data.signals[id]                                 = readValues<GenrouSignalInputs>(values);
      }
      else
      {
        throw std::invalid_argument(std::format("{}: no steady-state model for {}", id, kind));
      }
    }
    return data;
  }

  /// Fix the voltages and signal inputs that the input state gives
  void fixVariables(const InitializationData& data, SystemT& model)
  {
    for (const auto& [number, voltage] : data.voltage)
    {
      auto* bus = model.getBus(number);
      bus->fixVariable(static_cast<size_t>(OPF::BusInternalVariables::VR), voltage.Vr);
      bus->fixVariable(static_cast<size_t>(OPF::BusInternalVariables::VI), voltage.Vi);
    }
    for (const auto& [id, inputs] : data.signals)
    {
      const auto* machine = model.getDevice<Genrou>(id);
      for (const auto& [input, value] : inputs)
      {
        model.fixVariable(machine->signal(input).variableIndex(), value);
      }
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
      devices[branch.id] = {{"tap", std::get<double>(branch.parameters.at(OPF::BranchParameters::tap))},
                            {"phase", std::get<double>(branch.parameters.at(OPF::BranchParameters::phase))},
                            {"in_service", true}};
    }

    const auto write_current = [&]<typename DataT>(const DataT& device, const auto* solution)
    {
      const auto [ir, ii] = model.getBus(device.buses.at(DataT::Buses::bus))->current(solution->P(), solution->Q());
      devices[device.id]  = {{"ir", ir},
                             {"ii", ii},
                             {"in_service", std::get<bool>(device.parameters.at(DataT::Parameters::in_service))}};
    };
    for (const auto& load : data.load)
    {
      write_current(load, model.getDevice<OPF::Load>(load.id));
    }
    const std::span<const double> x(model.x().getData(), model.size());
    for (const auto& machine : data.genrou)
    {
      const auto* solution = model.getDevice<Genrou>(machine.id);
      write_current(machine, solution);

      auto& entry = devices[machine.id];
      for (const auto input : enum_values<GenrouSignalInputs>())
      {
        entry[std::string(enum_name(input))] = solution->signal(input).read(x, {});
      }
      for (const auto output : enum_values<GenrouSignalOutputs>())
      {
        entry[std::string(enum_name(output))] = solution->signal(output).read(x, {});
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
