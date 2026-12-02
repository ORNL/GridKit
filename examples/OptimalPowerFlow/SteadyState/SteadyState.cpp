/**
 * @file SteadyState.cpp
 * @brief Steady state of a PhasorDynamics case at the demand of a state.
 */

#include <array>
#include <cmath>
#include <exception>
#include <format>
#include <string>
#include <type_traits>

#include <IpIpoptApplication.hpp>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/OptimalPowerFlow/SystemModel.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModelData.hpp>
#include <GridKit/Solver/Optimization/IpoptInterface.hpp>
#include <GridKit/Utilities/CliArgs/CliArgs.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace OPF = GridKit::OptimalPowerFlow;
namespace PD  = GridKit::PhasorDynamics;

using GridKit::Utilities::ArgType;
using GridKit::Utilities::CliArgs;
using Log = GridKit::Utilities::Logger;

using DataT   = PD::SystemModelData<double, size_t>;
using SystemT = OPF::SystemModel<double, size_t>;

/// Scale the demand that the state gives by `factor`: the current of every ZIP load
void scaleDemand(DataT& data, double factor)
{
  for (auto& load : data.loadzip)
  {
    const GridKit::Model::InitialValueReader initial_values(load, "LoadZIP");
    for (const auto current : {PD::LoadZIPInitialValues::ir, PD::LoadZIPInitialValues::ii})
    {
      if (const auto value = initial_values.readReal(current))
      {
        load.initial_values[current] = factor * *value;
      }
    }
  }
}

/**
 * @brief Set the solution as the initial values of the case: each bus
 * voltage, and the current of each machine, converter, and load into its bus
 * on the system base
 */
void setState(DataT& data, SystemT& model)
{
  for (auto& entry : data.bus)
  {
    const auto* bus                                = model.getBus(entry.bus_id);
    entry.initial_values[PD::BusInitialValues::Vr] = bus->Vr();
    entry.initial_values[PD::BusInitialValues::Vi] = bus->Vi();
  }

  const auto current = [](auto& entry, const auto* device)
  {
    using InitialValue = typename std::remove_cvref_t<decltype(entry)>::InitialValues;

    entry.initial_values[InitialValue::ir] = device->Ir();
    entry.initial_values[InitialValue::ii] = device->Ii();
  };

  for (auto& entry : data.genclassical)
  {
    current(entry, model.getGenClassical(entry.disambiguation_string));
  }
  for (auto& entry : data.genrou)
  {
    current(entry, model.getGenrou(entry.disambiguation_string));
  }
  for (auto& entry : data.gensal)
  {
    current(entry, model.getGensal(entry.disambiguation_string));
  }
  for (auto& entry : data.regca)
  {
    current(entry, model.getRegca(entry.disambiguation_string));
  }

  // Current of the power of a load into its bus at the solved voltage
  const auto load_current = [&model](auto& entry, const OPF::Component<double, size_t>* load, size_t number)
  {
    using InitialValue = typename std::remove_cvref_t<decltype(entry)>::InitialValues;

    const auto*                 bus = model.getBus(number);
    const std::array<double, 2> voltage{bus->Vr(), bus->Vi()};
    std::array<double, 2>       power{};
    load->externalConstraints(nullptr, voltage.data(), power.data());

    const double v2                        = voltage[0] * voltage[0] + voltage[1] * voltage[1];
    entry.initial_values[InitialValue::ir] = (power[0] * voltage[0] + power[1] * voltage[1]) / v2;
    entry.initial_values[InitialValue::ii] = (power[0] * voltage[1] - power[1] * voltage[0]) / v2;
  };

  for (auto& entry : data.loadz)
  {
    load_current(entry, model.getLoadZ(entry.disambiguation_string), entry.buses.at(PD::LoadZBuses::bus));
  }
  for (auto& entry : data.loadzip)
  {
    load_current(entry, model.getLoadZIP(entry.disambiguation_string), entry.buses.at(PD::LoadZIPBuses::bus));
  }
}

int runApplication(int argc, const char* argv[])
{
  Log::raiseVerbosity(Log::SUMMARY);

  CliArgs args{{.name = {"--case-file", "-c"}, .help = "PhasorDynamics case file", .required = true},
               {.name     = {"--state-file", "-s"},
                .help     = "PhasorDynamics state file that gives the demand, taps, and service status",
                .required = true},
               {.name = {"--output-state-file", "-o"}, .help = "PhasorDynamics state file to write"},
               {.name     = {"--demand", "-d"},
                .help     = "Factor on the demand of every ZIP load",
                .type     = ArgType::Real,
                .defaults = 1.0},
               {.name     = {"--voltage-min"},
                .help     = "Lower limit of every bus voltage magnitude [p.u.]",
                .type     = ArgType::Real,
                .defaults = 0.9},
               {.name     = {"--voltage-max"},
                .help     = "Upper limit of every bus voltage magnitude [p.u.]",
                .type     = ArgType::Real,
                .defaults = 1.1},
               {.name = {"--reference-loading", "-r"}, .help = "Optimal loading to check", .type = ArgType::Real},
               {.name     = {"--max-iterations"},
                .help     = "Ipopt iterations after which the solve fails",
                .type     = ArgType::Integer,
                .defaults = 500},
               {.name     = {"--solver-tolerance"},
                .help     = "Ipopt convergence tolerance",
                .type     = ArgType::Real,
                .defaults = 1.0e-8},
               {.name     = {"--tolerance", "-t"},
                .help     = "Relative tolerance of the loading check",
                .type     = ArgType::Real,
                .defaults = 1.0e-6}};
  args.parseArgs(argc, argv);

  auto data = PD::parseSystemModelData(args["case-file"]());
  PD::applyState(args["state-file"](), data);
  scaleDemand(data, args["demand"].as<double>());

  SystemT model(data);
  model.setVoltageLimits(args["voltage-min"].as<double>(), args["voltage-max"].as<double>());
  if (model.allocate() != 0 || model.initialize() != 0)
  {
    return 1;
  }

  // Unrelaxed bounds keep the solution inside every limit
  Ipopt::SmartPtr<Ipopt::IpoptApplication> app = IpoptApplicationFactory();
  if (!app->Options()->SetNumericValue("tol", args["solver-tolerance"].as<double>())
      || !app->Options()->SetNumericValue("bound_relax_factor", 0.0)
      || !app->Options()->SetIntegerValue("max_iter", args["max-iterations"].as<int>()))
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

  for (const auto& entry : data.genclassical)
  {
    const auto* machine = model.getGenClassical(entry.disambiguation_string);
    Log::summary() << std::format("{}: Pm {:.6f} Efd {:.6f}\n", entry.disambiguation_string, machine->Pm(), machine->Efd());
  }
  for (const auto& entry : data.genrou)
  {
    const auto* machine = model.getGenrou(entry.disambiguation_string);
    Log::summary() << std::format("{}: Pm {:.6f} Efd {:.6f}\n", entry.disambiguation_string, machine->Pm(), machine->Efd());
  }
  for (const auto& entry : data.gensal)
  {
    const auto* machine = model.getGensal(entry.disambiguation_string);
    Log::summary() << std::format("{}: Pm {:.6f} Efd {:.6f}\n", entry.disambiguation_string, machine->Pm(), machine->Efd());
  }
  for (const auto& entry : data.regca)
  {
    const auto* converter = model.getRegca(entry.disambiguation_string);
    Log::summary() << std::format("{}: Ipcmd {:.6f} Iqcmd {:.6f}\n",
                                  entry.disambiguation_string,
                                  converter->Ipcmd(),
                                  converter->Iqcmd());
  }
  for (const auto& entry : data.reecb)
  {
    const auto* control = model.getReecb(entry.disambiguation_string);
    Log::summary() << std::format("{}: Pref {:.6f} Qext {:.6f}\n", entry.disambiguation_string, control->Pref(), control->Qext());
  }
  for (const auto& entry : data.repca)
  {
    const auto* control = model.getRepca(entry.disambiguation_string);
    Log::summary() << std::format("{}: Vref {:.6f} Qref {:.6f} Pref {:.6f}\n",
                                  entry.disambiguation_string,
                                  control->Vref(),
                                  control->Qref(),
                                  control->Pref());
  }
  for (const auto& entry : data.gastpti)
  {
    const auto* governor = model.getGastPti(entry.disambiguation_string);
    Log::summary() << std::format("{}: Xf {:.6f} Pref {:.6f}\n", entry.disambiguation_string, governor->Xf(), governor->Pref());
  }
  for (const auto& entry : data.hygov)
  {
    const auto* governor = model.getHygov(entry.disambiguation_string);
    Log::summary() << std::format("{}: G {:.6f} Pref {:.6f}\n", entry.disambiguation_string, governor->G(), governor->Pref());
  }
  for (const auto& entry : data.gov)
  {
    const auto* governor = model.getTgov1(entry.disambiguation_string);
    Log::summary() << std::format("{}: Pv {:.6f} Pref {:.6f}\n", entry.disambiguation_string, governor->Pv(), governor->Pref());
  }
  for (const auto& entry : data.esdc1a)
  {
    const auto* exciter = model.getEsdc1a(entry.disambiguation_string);
    Log::summary() << std::format("{}: Vr {:.6f} Vref {:.6f}\n", entry.disambiguation_string, exciter->Vr(), exciter->Vref());
  }
  for (const auto& entry : data.exciter)
  {
    const auto* exciter = model.getIeeet1(entry.disambiguation_string);
    Log::summary() << std::format("{}: Vr {:.6f} Vref {:.6f}\n", entry.disambiguation_string, exciter->Vr(), exciter->Vref());
  }
  for (const auto& entry : data.sexspti)
  {
    const auto* exciter = model.getSexsPti(entry.disambiguation_string);
    Log::summary() << std::format("{}: Vref {:.6f}\n", entry.disambiguation_string, exciter->Vref());
  }

  if (!args["output-state-file"].empty())
  {
    setState(data, model);
    PD::writeState(args["output-state-file"](), data);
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
