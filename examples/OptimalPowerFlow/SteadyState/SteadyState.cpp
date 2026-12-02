/**
 * @file SteadyState.cpp
 * @brief Steady state of the machines and controllers of a JSON case.
 */

#include <array>
#include <cmath>
#include <exception>
#include <filesystem>
#include <format>
#include <fstream>
#include <stdexcept>
#include <string>

#include <IpIpoptApplication.hpp>
#include <nlohmann/json.hpp>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/OptimalPowerFlow/Branch/BranchData.hpp>
#include <GridKit/Model/OptimalPowerFlow/Load/Load.hpp>
#include <GridKit/Model/OptimalPowerFlow/SystemModel.hpp>
#include <GridKit/Solver/Optimization/IpoptInterface.hpp>
#include <GridKit/Utilities/CliArgs/CliArgs.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace OPF = GridKit::OptimalPowerFlow;

using GridKit::Utilities::ArgType;
using GridKit::Utilities::CliArgs;
using Log = GridKit::Utilities::Logger;

using DataT   = OPF::SystemModelData<double, size_t>;
using SystemT = OPF::SystemModel<double, size_t>;

/// Scale the demand of every load by `factor`
void scaleDemand(DataT& data, double factor)
{
  for (auto& load : data.load)
  {
    const GridKit::Model::ParameterReader reader(load, "Load");
    for (const auto parameter : {OPF::LoadParameters::P,
                                 OPF::LoadParameters::Q,
                                 OPF::LoadParameters::Pi,
                                 OPF::LoadParameters::Qi,
                                 OPF::LoadParameters::Pz,
                                 OPF::LoadParameters::Qz})
    {
      if (const auto demand = reader.readReal(parameter))
      {
        load.parameters[parameter] = factor * *demand;
      }
    }
  }
}

/**
 * @brief Write the solution as a PhasorDynamics state file: each bus voltage,
 * the tap, phase shift, and service status that the case gives a branch, and
 * the current of each machine, converter, and load into its bus on the system
 * base
 */
void writeState(const std::filesystem::path& file, const DataT& data, SystemT& model)
{
  nlohmann::ordered_json state;
  state["header"]["format_version"]  = 0.2;
  state["header"]["format_revision"] = 0;

  for (const auto& entry : data.bus)
  {
    const auto* bus    = model.getBus(entry.number);
    auto&       values = state["buses"][std::to_string(entry.number)];
    values["Vr"]       = bus->Vr();
    values["Vi"]       = bus->Vi();
  }

  for (const auto& entry : data.branch)
  {
    const GridKit::Model::ParameterReader reader(entry, "Branch");

    const auto tap        = reader.readReal(OPF::BranchParameters::tap);
    const auto phase      = reader.readReal(OPF::BranchParameters::phase);
    const auto in_service = reader.readBool(OPF::BranchParameters::in_service);
    if (tap)
    {
      state["devices"][entry.id]["tap"] = *tap;
    }
    if (phase)
    {
      state["devices"][entry.id]["phase"] = *phase;
    }
    if (in_service)
    {
      state["devices"][entry.id]["in_service"] = *in_service;
    }
  }

  const auto current = [&state](const std::string& id, const auto* device)
  {
    auto& values = state["devices"][id];
    values["ir"] = device->Ir();
    values["ii"] = device->Ii();
  };

  for (const auto& entry : data.genclassical)
  {
    current(entry.id, model.getGenClassical(entry.id));
  }
  for (const auto& entry : data.genrou)
  {
    current(entry.id, model.getGenrou(entry.id));
  }
  for (const auto& entry : data.gensal)
  {
    current(entry.id, model.getGensal(entry.id));
  }
  for (const auto& entry : data.regca)
  {
    current(entry.id, model.getRegca(entry.id));
  }

  for (const auto& entry : data.load)
  {
    const OPF::Load<double, size_t>       load(entry);
    const OPF::Component<double, size_t>& device = load;
    const auto*                           bus    = model.getBus(entry.ports.at(OPF::LoadPorts::bus));

    // Power of the load into its bus at the solved voltage
    const std::array<double, 2> voltage{bus->Vr(), bus->Vi()};
    std::array<double, 2>       power{};
    device.externalConstraints(nullptr, voltage.data(), power.data());

    const double v2     = voltage[0] * voltage[0] + voltage[1] * voltage[1];
    auto&        values = state["devices"][entry.id];
    values["ir"]        = (power[0] * voltage[0] + power[1] * voltage[1]) / v2;
    values["ii"]        = (power[0] * voltage[1] - power[1] * voltage[0]) / v2;
  }

  std::ofstream stream(file);
  if (!stream)
  {
    throw std::runtime_error("Could not open file " + file.string());
  }

  constexpr int indent = 4;
  stream << state.dump(indent) << '\n';
}

int runApplication(int argc, const char* argv[])
{
  Log::raiseVerbosity(Log::SUMMARY);

  CliArgs args{{.name = {"--case-file", "-c"}, .help = "JSON case file", .required = true},
               {.name = {"--state-file", "-s"}, .help = "PhasorDynamics state file to write"},
               {.name = {"--reference-loading", "-r"}, .help = "Optimal loading to check", .type = ArgType::Real},
               {.name     = {"--demand", "-d"},
                .help     = "Factor on the demand of every load",
                .type     = ArgType::Real,
                .defaults = 1.0},
               {.name     = {"--solver-tolerance"},
                .help     = "Ipopt convergence tolerance",
                .type     = ArgType::Real,
                .defaults = 1.0e-8},
               {.name     = {"--tolerance", "-t"},
                .help     = "Relative tolerance of the loading check",
                .type     = ArgType::Real,
                .defaults = 1.0e-6}};
  args.parseArgs(argc, argv);

  auto data = OPF::parseSystemModelData(args["case-file"]());
  scaleDemand(data, args["demand"].as<double>());

  SystemT model(data);
  if (model.allocate() != 0 || model.initialize() != 0)
  {
    return 1;
  }

  // Unrelaxed bounds keep the solution inside every limit
  Ipopt::SmartPtr<Ipopt::IpoptApplication> app = IpoptApplicationFactory();
  if (!app->Options()->SetNumericValue("tol", args["solver-tolerance"].as<double>())
      || !app->Options()->SetNumericValue("bound_relax_factor", 0.0))
  {
    return 1;
  }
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

  const double loading = model.f();
  Log::summary() << std::format("Optimal loading {:.6f}\n", loading);

  for (const auto& genclassical : data.genclassical)
  {
    const auto* machine = model.getGenClassical(genclassical.id);
    Log::summary() << std::format("{}: Pm {:.6f} Efd {:.6f}\n", genclassical.id, machine->Pm(), machine->Efd());
  }
  for (const auto& genrou : data.genrou)
  {
    const auto* machine = model.getGenrou(genrou.id);
    Log::summary() << std::format("{}: Pm {:.6f} Efd {:.6f}\n", genrou.id, machine->Pm(), machine->Efd());
  }
  for (const auto& gensal : data.gensal)
  {
    const auto* machine = model.getGensal(gensal.id);
    Log::summary() << std::format("{}: Pm {:.6f} Efd {:.6f}\n", gensal.id, machine->Pm(), machine->Efd());
  }
  for (const auto& regca : data.regca)
  {
    const auto* converter = model.getRegca(regca.id);
    Log::summary() << std::format("{}: Ipcmd {:.6f} Iqcmd {:.6f}\n", regca.id, converter->Ipcmd(), converter->Iqcmd());
  }
  for (const auto& reecb : data.reecb)
  {
    const auto* control = model.getReecb(reecb.id);
    Log::summary() << std::format("{}: Pref {:.6f} Qext {:.6f}\n", reecb.id, control->Pref(), control->Qext());
  }
  for (const auto& repca : data.repca)
  {
    const auto* control = model.getRepca(repca.id);
    Log::summary() << std::format("{}: Vref {:.6f} Qref {:.6f} Pref {:.6f}\n",
                                  repca.id,
                                  control->Vref(),
                                  control->Qref(),
                                  control->Pref());
  }
  for (const auto& gastpti : data.gastpti)
  {
    const auto* governor = model.getGastPti(gastpti.id);
    Log::summary() << std::format("{}: Xf {:.6f} Pref {:.6f}\n", gastpti.id, governor->Xf(), governor->Pref());
  }
  for (const auto& hygov : data.hygov)
  {
    const auto* governor = model.getHygov(hygov.id);
    Log::summary() << std::format("{}: G {:.6f} Pref {:.6f}\n", hygov.id, governor->G(), governor->Pref());
  }
  for (const auto& tgov1 : data.tgov1)
  {
    const auto* governor = model.getTgov1(tgov1.id);
    Log::summary() << std::format("{}: Pv {:.6f} Pref {:.6f}\n", tgov1.id, governor->Pv(), governor->Pref());
  }
  for (const auto& esdc1a : data.esdc1a)
  {
    const auto* exciter = model.getEsdc1a(esdc1a.id);
    Log::summary() << std::format("{}: Vr {:.6f} Vref {:.6f}\n", esdc1a.id, exciter->Vr(), exciter->Vref());
  }
  for (const auto& ieeet1 : data.ieeet1)
  {
    const auto* exciter = model.getIeeet1(ieeet1.id);
    Log::summary() << std::format("{}: Vr {:.6f} Vref {:.6f}\n", ieeet1.id, exciter->Vr(), exciter->Vref());
  }
  for (const auto& sexspti : data.sexspti)
  {
    const auto* exciter = model.getSexsPti(sexspti.id);
    Log::summary() << std::format("{}: Vref {:.6f}\n", sexspti.id, exciter->Vref());
  }

  if (!args["state-file"].empty())
  {
    writeState(args["state-file"](), data, model);
  }

  // A reference loading turns the solve into a check
  if (!args["reference-loading"].empty())
  {
    const double reference = args["reference-loading"].as<double>();
    const double error     = std::abs(loading - reference) / std::abs(reference);
    if (error > args["tolerance"].as<double>())
    {
      Log::error() << std::format("Optimal loading differs from the reference {} by {:.1e}\n", reference, error);
      return 1;
    }
  }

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
    Log::error() << "SteadyState failed: " << error.what() << '\n';
  }

  return 1;
}
