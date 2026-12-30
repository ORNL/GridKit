/**
 * @file Initialization.cpp
 * @brief Complete initial state of a PhasorDynamics case from its slack voltage and
 * load power.
 */

#include <cmath>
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

  /// Bus voltage from the input state
  struct Voltage
  {
    double Vr; ///< \f$V_\mathrm{r}\f$ Real voltage [p.u.]
    double Vi; ///< \f$V_\mathrm{i}\f$ Imaginary voltage [p.u.]
  };

  /// The case and the values that the input state gives
  struct InitializationData
  {
    OPF::SystemModelData<>                                      system;
    std::map<size_t, Voltage>                                   voltage;
    std::map<std::string, std::map<GenrouSignalInputs, double>> signals;
  };

  /// Values of the entries that `enum_type` names
  template <typename enum_type>
  std::map<enum_type, double> readValues(const json& entries)
  {
    std::map<enum_type, double> values;
    for (const auto name : enum_values<enum_type>())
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
      throw std::invalid_argument("Initialization does not support subsystems.");
    }

    InitializationData data;
    auto&              system = data.system;
    network.at("params").at("va_base").get_to(system.va_base);

    const auto& buses = state.at("buses");
    for (const auto& entry : network.at("buses"))
    {
      if (entry.at("class") != "Bus")
      {
        throw std::invalid_argument(std::format("No steady-state model for {}.",
                                                entry.at("class").get<std::string>()));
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
          throw std::invalid_argument(
              "Bus " + number + ": supplied voltage must be nonzero.");
        }
        data.voltage.emplace(bus.number, voltage);
      }
    }
    if (data.voltage.empty())
    {
      throw std::invalid_argument("The state needs the voltage of at least one bus.");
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
          throw std::invalid_argument(
              id + ": PhasorDynamics cannot initialize an out-of-service branch.");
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
          throw std::invalid_argument(
              std::format("{}: initial p and q are required.", id));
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
        for (const auto& [parameter, value] :
             readValues<GenrouParameters>(entry.at("params")))
        {
          machine.parameters[parameter] = value;
        }
        machine.parameters[GenrouParameters::in_service] = in_service;

        data.signals[id] = readValues<GenrouSignalInputs>(values);
      }
      else
      {
        throw std::invalid_argument(
            std::format("{}: no steady-state model for {}.", id, kind));
      }
    }
    return data;
  }

  /// Start at the supplied voltages and signal inputs and hold them fixed.
  int applyState(const InitializationData& data, SystemT& model)
  {
    const auto VR = static_cast<size_t>(OPF::BusInternalVariables::VR);
    const auto VI = static_cast<size_t>(OPF::BusInternalVariables::VI);
    for (const auto& [number, voltage] : data.voltage)
    {
      auto* bus = model.getBus(number);
      if (bus->fixVariable(VR, voltage.Vr) != 0
          || bus->fixVariable(VI, voltage.Vi) != 0)
      {
        Log::error() << "Failed to set system state.\n";
        return 1;
      }
      bus->x().getData()[VR] = voltage.Vr;
      bus->x().getData()[VI] = voltage.Vi;
      bus->x().setDataUpdated();
    }
    for (const auto& [id, inputs] : data.signals)
    {
      const auto* machine = model.getDevice<Genrou>(id);
      for (const auto& [input, value] : inputs)
      {
        const auto column = machine->signalIndex(input);
        if (model.fixVariable(column, value) != 0)
        {
          Log::error() << "Failed to set system state.\n";
          return 1;
        }
        model.x().getData()[column] = value;
      }
    }
    model.x().setDataUpdated();
    return 0;
  }

  void writeState(std::ostream&                 stream,
                  const OPF::SystemModelData<>& data,
                  SystemT&                      model)
  {
    if (model.evaluateConstraints() != 0)
    {
      throw std::runtime_error("Could not evaluate terminal power.");
    }

    nlohmann::ordered_json state;
    state["header"] = {{"format_version", 0.2}, {"format_revision", 0}};
    auto& buses     = state["buses"];
    for (const auto& bus : data.bus)
    {
      const auto* solution              = model.getBus(bus.number);
      buses[std::to_string(bus.number)] = {{"Vr", solution->Vr()},
                                           {"Vi", solution->Vi()}};
    }

    auto& devices = state["devices"];
    for (const auto& branch : data.branch)
    {
      const auto& tap    = branch.parameters.at(OPF::BranchParameters::tap);
      const auto& phase  = branch.parameters.at(OPF::BranchParameters::phase);
      devices[branch.id] = {{"tap", std::get<double>(tap)},
                            {"phase", std::get<double>(phase)},
                            {"in_service", true}};
    }

    const auto write_current =
        [&]<typename data_type>(const data_type& device, const auto* solution)
    {
      const auto* bus     = model.getBus(device.ports.at(data_type::Ports::bus));
      const auto  current = bus->current(solution->P(), solution->Q());
      if (!std::isfinite(current.ir) || !std::isfinite(current.ii))
      {
        throw std::runtime_error(device.id + ": nonfinite terminal current.");
      }
      const auto& status = device.parameters.at(data_type::Parameters::in_service);
      devices[device.id] = {{"ir", current.ir},
                            {"ii", current.ii},
                            {"in_service", std::get<bool>(status)}};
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
        entry[std::string(enum_name(input))] = x[solution->signalIndex(input)];
      }
      for (const auto output : enum_values<GenrouSignalOutputs>())
      {
        entry[std::string(enum_name(output))] = x[solution->signalIndex(output)];
      }
    }

    stream << state.dump(4) << '\n';
    if (!stream)
    {
      throw std::runtime_error("Could not write the state file.");
    }
  }
} // namespace

int runApplication(int argc, const char* argv[])
{
  CliArgs args{{.name     = {"--case-file", "-c"},
                .help     = "PhasorDynamics case file",
                .required = true},
               {.name     = {"--state-file", "-s"},
                .help     = "Input state with the slack voltage and load power",
                .required = true},
               {.name     = {"--output-state-file", "-o"},
                .help     = "Complete PhasorDynamics state file to write",
                .required = true},
               {.name     = {"--voltage-min"},
                .help     = "Lower limit for unspecified bus voltages [p.u.]",
                .type     = ArgType::Real,
                .defaults = 0.9},
               {.name     = {"--voltage-max"},
                .help     = "Upper limit for unspecified bus voltages [p.u.]",
                .type     = ArgType::Real,
                .defaults = 1.1}};
  args.parseArgs(argc, argv);

  std::ifstream case_file(args["case-file"]());
  std::ifstream state_file(args["state-file"]());
  if (!case_file || !state_file)
  {
    Log::error() << "Could not open the case or input state file.\n";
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
  if (model.allocate() != 0 || model.initialize() != 0
      || applyState(data, model) != 0)
  {
    Log::error() << "Failed to configure model.\n";
    return 1;
  }

  // Unrelaxed bounds keep the solution inside every limit
  Ipopt::SmartPtr<Ipopt::IpoptApplication> app = IpoptApplicationFactory();
  if (!app->Options()->SetNumericValue("bound_relax_factor", 0.0)
      || app->Initialize() != Ipopt::Solve_Succeeded)
  {
    Log::error() << "Failed to configure solver.\n";
    return 1;
  }

  Ipopt::SmartPtr<Ipopt::TNLP> problem =
      new AnalysisManager::SteadyState::IpoptInterface<double, size_t>(&model);
  if (app->OptimizeTNLP(problem) != Ipopt::Solve_Succeeded)
  {
    Log::error() << "Ipopt did not find a steady state.\n";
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
