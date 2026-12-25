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
#include <initializer_list>
#include <map>
#include <set>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

#include <IpIpoptApplication.hpp>
#include <IpIpoptCalculatedQuantities.hpp>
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
  using GridKit::Utilities::enum_name;
  using GridKit::Utilities::enum_values;
  using SystemT = OPF::SystemModel<double, size_t>;
  using json    = nlohmann::json;

  /// Stop at the first feasible dispatch, independent of the objective and multipliers.
  class InitializationProblem final : public AnalysisManager::SteadyState::IpoptInterface<double, size_t>
  {
  public:
    InitializationProblem(SystemT& model, double tolerance)
      : IpoptInterface(&model),
        tolerance_(tolerance)
    {
    }

    bool intermediate_callback(Ipopt::AlgorithmMode mode,
                               ipindex,
                               ipnumber,
                               ipnumber,
                               ipnumber,
                               ipnumber,
                               ipnumber,
                               ipnumber,
                               ipnumber,
                               ipnumber,
                               ipindex,
                               const Ipopt::IpoptData*,
                               Ipopt::IpoptCalculatedQuantities* quantities) override
    {
      // Restoration uses a different set of constraints.
      return mode != Ipopt::RegularMode
             || quantities->unscaled_curr_nlp_constraint_violation(Ipopt::NORM_MAX) > tolerance_
             || quantities->unscaled_curr_orig_bounds_violation(Ipopt::NORM_MAX) > tolerance_;
    }

  private:
    const double tolerance_;
  };

  struct Voltage
  {
    double Vr;
    double Vi;
  };

  /// The case and the values that the input state gives
  struct InitializationData
  {
    OPF::SystemModelData<>                               system;
    std::map<size_t, Voltage>                            voltage;
    std::map<std::string, std::map<std::string, double>> signals;
  };

  /// Visit the data and the solution through the same typed ports.
  void forEachDevice(const OPF::SystemModelData<>& data, SystemT& model, const auto& visit)
  {
    for (const auto& device : data.genrou)
    {
      visit(device, *model.getGenrou(device.id));
    }
    for (const auto& device : data.gensal)
    {
      visit(device, *model.getGensal(device.id));
    }
    for (const auto& device : data.genclassical)
    {
      visit(device, *model.getGenClassical(device.id));
    }
    for (const auto& device : data.tgov1)
    {
      visit(device, *model.getTgov1(device.id));
    }
    for (const auto& device : data.gastpti)
    {
      visit(device, *model.getGastPti(device.id));
    }
    for (const auto& device : data.hygov)
    {
      visit(device, *model.getHygov(device.id));
    }
    for (const auto& device : data.sexspti)
    {
      visit(device, *model.getSexsPti(device.id));
    }
    for (const auto& device : data.ieeet1)
    {
      visit(device, *model.getIeeet1(device.id));
    }
    for (const auto& device : data.esdc1a)
    {
      visit(device, *model.getEsdc1a(device.id));
    }
    for (const auto& device : data.scrx)
    {
      visit(device, *model.getScrx(device.id));
    }
    for (const auto& device : data.ieeest)
    {
      visit(device, *model.getIeeest(device.id));
    }
    for (const auto& device : data.regca)
    {
      visit(device, *model.getRegca(device.id));
    }
    for (const auto& device : data.reecb)
    {
      visit(device, *model.getReecb(device.id));
    }
    for (const auto& device : data.repca)
    {
      visit(device, *model.getRepca(device.id));
    }
  }

  template <typename DataT>
  void forEachSignal(const DataT&, const auto& solution, const auto& visit)
  {
    for (const auto input : enum_values<typename DataT::SignalInputs>())
    {
      visit(std::string(enum_name(input)), solution.signal(input));
    }
    for (const auto output : enum_values<typename DataT::SignalOutputs>())
    {
      visit(std::string(enum_name(output)), solution.signal(output));
    }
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
      const bool infinite = entry.at("class") == "BusInfinite";
      if (entry.at("class") != "Bus" && !infinite)
      {
        throw std::invalid_argument(std::format("No steady-state model for {}", entry.at("class").get<std::string>()));
      }

      auto& bus = system.bus.emplace_back();
      entry.at("number").get_to(bus.number);
      const auto number = std::to_string(bus.number);
      if (infinite)
      {
        if (!buses.contains(number))
        {
          throw std::invalid_argument(std::format("Infinite bus {} needs a specified voltage", number));
        }
        bus.parameters[OPF::BusParameters::infinite] = true;
      }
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

      // Read the steady-state parameters and retain the dynamic model's port names.
      const auto read_device = [&]<typename DataT>(DataT& device, std::initializer_list<const char*> dynamic_parameters, std::initializer_list<const char*> required_ports = {})
      {
        using Parameters = typename DataT::Parameters;
        device.id        = id;
        auto params      = entry.at("params");
        for (const auto key : dynamic_parameters)
        {
          params.erase(key);
        }
        device.parameters = OPF::readParameters<Parameters, double, size_t>(params, id);
        if constexpr (requires { Parameters::in_service; })
        {
          device.parameters[Parameters::in_service] = in_service;
        }
        const auto& ports = entry.at("ports");
        for (const auto port : required_ports)
        {
          if (!ports.contains(port))
          {
            throw std::invalid_argument(std::format("{}: required port '{}' is missing", id, port));
          }
        }
        OPF::readPorts(ports, device);
        for (const auto& [key, value] : values.items())
        {
          if (key == "in_service" && requires { Parameters::in_service; })
          {
            continue;
          }
          if (!GridKit::Utilities::enum_cast<typename DataT::SignalOutputs>(key))
          {
            OPF::enumKey<typename DataT::SignalInputs>(key, "signal", id);
          }
          value.get_to(data.signals[id][key]);
        }
      };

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
      else if (kind == "LoadZ")
      {
        auto& load = system.load.emplace_back();
        load.id    = id;
        OPF::readPorts(entry.at("ports"), load);
        const double r  = entry.at("params").value("R", 0.1);
        const double x  = entry.at("params").value("X", 0.01);
        const double z2 = r * r + x * x;
        if (z2 == 0.0)
        {
          throw std::invalid_argument(id + ": zero load impedance");
        }
        load.parameters[OPF::LoadParameters::Pz]         = r / z2;
        load.parameters[OPF::LoadParameters::Qz]         = x / z2;
        load.parameters[OPF::LoadParameters::in_service] = in_service;
      }
      else if (kind == "Genrou")
      {
        read_device(system.genrou.emplace_back(), {"H", "D", "Tdop", "Tdopp", "Tqop", "Tqopp", "Xdp", "Xqp"});
      }
      else if (kind == "Gensal")
      {
        read_device(system.gensal.emplace_back(), {"H", "D", "Tdop", "Tdopp", "Tqopp", "Xdpp", "Xl"});
      }
      else if (kind == "GenClassical")
      {
        read_device(system.genclassical.emplace_back(), {"H", "D"});
      }
      else if (kind == "Tgov1")
      {
        read_device(system.tgov1.emplace_back(), {"T1", "T2", "T3"}, {"pmech"});
      }
      else if (kind == "GastPti")
      {
        read_device(system.gastpti.emplace_back(), {"T1", "T2", "T3"}, {"pmech"});
      }
      else if (kind == "Hygov")
      {
        read_device(system.hygov.emplace_back(), {"Rtemp", "Tr", "Tf", "Tg", "Velm", "Tw", "Dturb", "Tn", "Tnp", "db1", "db2"}, {"pmech"});
      }
      else if (kind == "SexsPti")
      {
        read_device(system.sexspti.emplace_back(), {"Ta", "Tb", "Te"}, {"efd"});
      }
      else if (kind == "Ieeet1")
      {
        read_device(system.ieeet1.emplace_back(), {"Tr", "Ta", "Te", "Kf", "Tf"}, {"efd"});
      }
      else if (kind == "Esdc1a")
      {
        if (entry.at("params").value("Spdmlt", false) && !entry.at("ports").contains("speed"))
        {
          throw std::invalid_argument(id + ": speed is required when Spdmlt is enabled");
        }
        read_device(system.esdc1a.emplace_back(), {"Tr", "Ta", "Tb", "Tc", "Te", "Kf", "Tf1"}, {"efd"});
      }
      else if (kind == "Scrx")
      {
        read_device(system.scrx.emplace_back(), {"Ta", "Tb", "Rc_Rfd"}, {"efd"});
      }
      else if (kind == "Ieeest")
      {
        read_device(system.ieeest.emplace_back(), {"A1", "A2", "A3", "A4", "A5", "A6", "T1", "T2", "T3", "T4", "T5", "Vcl", "Vcu", "Tdelay"}, {"input"});
      }
      else if (kind == "Regca")
      {
        read_device(system.regca.emplace_back(), {"Tg", "TM", "Rqmax", "Rqmin", "Rpmax", "Qmin", "Khv", "Xe"});
      }
      else if (kind == "Reecb")
      {
        read_device(system.reecb.emplace_back(), {"Trv", "Tp", "Vdip", "Vup", "Kqp", "Kqi", "Kvp", "Kvi", "Tiq", "Tpord", "dPmax", "dPmin"});
      }
      else if (kind == "Repca")
      {
        read_device(system.repca.emplace_back(), {"Tfltr", "Vfrz", "Kp", "Ki", "Tft", "Tfv", "Tp", "Ddn", "Dup", "Kpg", "Kig", "Tlag"}, {"ir", "ii", "p", "q"});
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

    std::map<size_t, size_t>                   generators_at;
    std::map<size_t, size_t>                   mechanical_bus;
    std::map<size_t, std::map<size_t, double>> specified;

    const auto collect = [&]<typename DataT>(const DataT& device, const auto& solution)
    {
      using Inputs  = typename DataT::SignalInputs;
      using Outputs = typename DataT::SignalOutputs;
      using Params  = typename DataT::Parameters;
      size_t number{};
      if constexpr (requires { DataT::Buses::bus; })
      {
        number = device.buses.at(DataT::Buses::bus);
        if constexpr (requires { Params::in_service; })
        {
          const GridKit::Model::ParameterReader settings(device, device.id.c_str());
          if (settings.readBool(Params::in_service).value_or(true))
          {
            ++generators_at[number];
          }
          if constexpr (requires { Inputs::pmech; })
          {
            mechanical_bus.emplace(solution.signal(Inputs::pmech).variableIndex(), number);
          }
        }
      }
      else if constexpr (requires { Outputs::pmech; })
      {
        // A governor belongs to the island of the machine it drives.
        const auto bus = mechanical_bus.find(solution.signal(Outputs::pmech).variableIndex());
        if (bus == mechanical_bus.end())
        {
          throw std::invalid_argument(device.id + ": pmech must supply a machine");
        }
        number = bus->second;
      }
      else
      {
        return;
      }
      const auto known = data.signals.find(device.id);
      if (known == data.signals.end())
      {
        return;
      }
      // A shared signal has a single system index even if both ends specify it.
      for (const auto& [name, value] : known->second)
      {
        const auto           input = GridKit::Utilities::enum_cast<Inputs>(name);
        constexpr std::array controls{"pmech", "efd", "vref", "pref", "ipcmd", "iqcmd", "qext", "pfaref", "qref"};
        if (input && std::ranges::find(controls, name) != controls.end())
        {
          specified[number].emplace(solution.signal(*input).variableIndex(), value);
        }
      }
    };
    forEachDevice(data.system, model, collect);

    std::set<size_t> visited;
    for (const auto& bus : data.system.bus)
    {
      if (!visited.insert(bus.number).second)
      {
        continue;
      }
      std::vector<size_t> island{bus.number};
      size_t              references  = 0;
      bool                has_voltage = false;
      size_t              generators  = 0;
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
        generators += generators_at[number];
        if (const auto v = data.voltage.find(number); v != data.voltage.end())
        {
          model.getBus(number)->fixVariable(static_cast<size_t>(OPF::BusInternalVariables::VR), v->second.Vr);
          model.getBus(number)->fixVariable(static_cast<size_t>(OPF::BusInternalVariables::VI), v->second.Vi);
          has_voltage = true;
          if (!model.getBus(number)->infinite())
          {
            ++references;
          }
        }
      }
      if (!has_voltage)
      {
        throw std::invalid_argument(std::format("Island containing bus {} needs a specified voltage", bus.number));
      }

      // Each online source adds P and Q. A fixed voltage at an ordinary bus determines two unknowns.
      // Check any remaining specifications against the solution instead of adding redundant equations.
      size_t free = 0;
      if (generators > references)
      {
        free = 2 * (generators - references);
      }
      for (const auto number : island)
      {
        for (const auto& [index, value] : specified[number])
        {
          if (free == 0)
          {
            break;
          }
          model.fixVariable(index, value);
          --free;
        }
      }
    }
  }

  void checkSolution(const InitializationData& data, SystemT& model, double tolerance)
  {
    if (model.evaluateConstraints() != 0)
    {
      throw std::runtime_error("Could not evaluate the steady-state constraints");
    }
    const auto check_bounds = [tolerance](const auto& values, const auto& lower, const auto& upper)
    {
      for (size_t i = 0; i < values.getSize(); ++i)
      {
        const double value = values.getData()[i];
        if (!std::isfinite(value) || value < lower.getData()[i] - tolerance || value > upper.getData()[i] + tolerance)
        {
          throw std::runtime_error("Ipopt did not find a feasible steady state");
        }
      }
    };
    check_bounds(model.x(), model.xLower(), model.xUpper());
    check_bounds(model.g(), model.gLower(), model.gUpper());

    const std::span<const double> x(model.x().getData(), model.size());

    const auto check_device = [&](const auto& device, const auto& solution)
    {
      const auto known = data.signals.find(device.id);
      if (known == data.signals.end())
      {
        return;
      }
      const auto check = [&](const auto& name, const auto& signal)
      {
        const auto value = known->second.find(name);
        if (value == known->second.end())
        {
          return;
        }
        const double actual = signal.read(x, {});
        if (!std::isfinite(actual) || std::abs(actual - value->second) > tolerance)
        {
          throw std::invalid_argument(std::format("{}: specified {} is {}, steady state requires {}", device.id, name, value->second, actual));
        }
      };
      forEachSignal(device, solution, check);
    };
    forEachDevice(data.system, model, check_device);
  }

  void writeState(std::ostream& stream, const OPF::SystemModelData<>& data, SystemT& model)
  {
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

    const auto write_device = [&]<typename DataT>(const DataT& device, const auto& solution)
    {
      if constexpr (requires { DataT::Parameters::in_service; })
      {
        write_current(device, &solution);
      }
      auto&      entry        = devices[device.id];
      const auto write_signal = [&](const auto& name, const auto& signal)
      { entry[name] = signal.read(x, {}); };
      forEachSignal(device, solution, write_signal);
    };
    forEachDevice(data, model, write_device);

    stream << state.dump(4) << '\n';
    if (!stream)
    {
      throw std::runtime_error("Could not write the state file");
    }
  }
} // namespace

int runApplication(int argc, const char* argv[])
{
  Log::raiseVerbosity(Log::SUMMARY);

  CliArgs args{{.name = {"--case-file", "-c"}, .help = "PhasorDynamics case file", .required = true},
               {.name     = {"--state-file", "-s"},
                .help     = "Input state with the slack voltage and load power",
                .required = true},
               {.name     = {"--output-state-file", "-o"},
                .help     = "Complete PhasorDynamics state file to write",
                .required = true},
               {.name = {"--voltage-guess-file"},
                .help = "Prior state file with starting voltages for unspecified buses"},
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

  if (!args["voltage-guess-file"].empty())
  {
    std::ifstream guess_file(args["voltage-guess-file"]());
    if (!guess_file)
    {
      throw std::invalid_argument("Could not open the voltage guess file");
    }
    const auto  guess = json::parse(guess_file);
    const auto& buses = guess.at("buses");
    for (const auto& bus : data.system.bus)
    {
      const auto voltage = buses.find(std::to_string(bus.number));
      if (!data.voltage.contains(bus.number) && voltage != buses.end())
      {
        auto* x = model.getBus(bus.number)->x().getData();
        voltage->at("Vr").get_to(x[static_cast<size_t>(OPF::BusInternalVariables::VR)]);
        voltage->at("Vi").get_to(x[static_cast<size_t>(OPF::BusInternalVariables::VI)]);
      }
    }
    model.x().setDataUpdated();
  }

  // Unrelaxed bounds keep the solution inside every limit
  Ipopt::SmartPtr<Ipopt::IpoptApplication> app = IpoptApplicationFactory();
  if (!app->Options()->SetNumericValue("bound_relax_factor", 0.0)
      || !app->Options()->SetNumericValue("constr_viol_tol", 1e-6)
      || app->Initialize() != Ipopt::Solve_Succeeded)
  {
    return 1;
  }

  double tolerance;
  app->Options()->GetNumericValue("constr_viol_tol", tolerance, "");
  Ipopt::SmartPtr<Ipopt::TNLP> problem = new InitializationProblem(model, tolerance);
  const auto                   status  = app->OptimizeTNLP(problem);
  if (status != Ipopt::User_Requested_Stop && status != Ipopt::Solve_Succeeded
      && status != Ipopt::Solved_To_Acceptable_Level && status != Ipopt::Feasible_Point_Found)
  {
    Log::error() << "Ipopt did not find a steady state\n";
    return 1;
  }

  checkSolution(data, model, tolerance);

  std::ofstream output(args["output-state-file"]());
  writeState(output, data.system, model);
  Log::summary() << "Wrote a feasible steady state to " << args["output-state-file"]() << '\n';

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
