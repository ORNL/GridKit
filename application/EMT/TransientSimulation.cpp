/**
 * @file TransientSimulation.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT transient simulation of a solver file.
 */

#include <chrono>
#include <exception>

#include <GridKit/Model/EMT/CaseReader.hpp>
#include <GridKit/Model/EMT/SystemModel.hpp>
#include <GridKit/Solver/Dynamic/Ida.hpp>

#include "AnalysisUtilities.hpp"

using namespace AnalysisManager::Sundials;
using namespace GridKit::EMT;

using scalar_type = double;
using real_type   = double;
using index_type  = size_t;

/// Relative change of the BDF coefficient at which the Newton matrix is refreshed
static constexpr real_type JACOBIAN_UPDATE_THRESHOLD = 0.1;

int runApplication(int argc, const char* argv[])
{
  Log::raiseVerbosity(Log::SUMMARY);

  checkCommandLine(argc, "TransientSimulation");
  auto solver_data = parseSolverData(argv[1]);

  using System = SystemModel<scalar_type, index_type>;
  CaseReader reader(solver_data.system_model_file, solver_data.state_file);
  System     sys(reader.header(), System::Network::compact);
  bool       selected = false;
  const auto append   = [&](SystemModelData<>& group)
  {
    for (const auto& device : group.device)
    {
      auto label = solver_data.event_labels.find(device.disambiguation_string);
      if (label != solver_data.event_labels.end())
      {
        if (!label->second.empty())
          throw std::invalid_argument("Repeated event device " + label->first);
        label->second = device.label();
      }
    }
    selected |= applyMonitors(solver_data.monitors, group);
    sys.append(group);
  };
  SystemModelData<> group;
  while (reader.read(group))
    append(group);
  // Keep the requested separator buses addressable for block KLU.
  sys.releaseBuses(solver_data.interface_buses);
  for (auto& event : solver_data.events)
    for (auto& change : event.changes)
    {
      const auto& label = solver_data.event_labels.at(change.label);
      if (label.empty())
        throw std::invalid_argument("Unknown event device " + change.label);
      change.label = label;
    }
  if (!solver_data.output_file.empty() && !selected)
    throw std::invalid_argument("An output file requires at least one selected monitor");
  if (!solver_data.output_file.empty()
      && sys.addMonitorSink({GridKit::Model::VariableMonitorFormat::CSV,
                             solver_data.output_file.string(),
                             ",",
                             solver_data.output_layout})
             != 0)
  {
    return 1;
  }
  if (sys.allocate() != 0)
  {
    return 1;
  }

  Ida<scalar_type, index_type> ida(&sys);
  if (solver_data.block_klu)
  {
#ifdef GRIDKIT_ENABLE_SUNDIALS_SPARSE
    std::vector<sunindextype> variables;
    for (const auto id : solver_data.interface_buses)
    {
      const auto& indices = sys.getBus(id)->getVariableIndices();
      for (index_type k = 0; k < indices.getSize(); ++k)
      {
        const auto index = indices.getData()[k];
        if (!std::in_range<sunindextype>(index))
        {
          throw std::overflow_error("Bus index exceeds SUNDIALS range");
        }
        variables.push_back(static_cast<sunindextype>(index));
      }
    }
    ida.setBlockKlu(std::move(variables), !solver_data.partition_costs.empty());
#else
    throw std::runtime_error("Block KLU requires sparse SUNDIALS support");
#endif
  }
  ida.setTolerance(solver_data.rel_tol, solver_data.abs_tol);
  ida.setFixedStep(solver_data.dt_fixed);
  ida.setMaxSteps(solver_data.max_steps);
  ida.setMaxOrder(solver_data.max_order);
  // The waves of a line are algebraic, and so can be the voltages at its ends
  ida.setSuppressAlgebraicErrors(solver_data.suppress_algebraic_errors.value_or(!sys.hasHistory()));
  ida.setJacobianUpdateThreshold(JACOBIAN_UPDATE_THRESHOLD);
  ida.setConsistentICType(solver_data.consistent_ic_type);
  // The state is consistent, so the integration starts from it as given
  if (ida.configureSimulation() != 0 || ida.initializeSimulation(0.0, false) != 0)
  {
    return 1;
  }

  const auto start = std::chrono::steady_clock::now();

  for (const auto& event : solver_data.events)
  {
    // End a step at the event so the algebraic constraints hold there.
    ida.setStopTime(event.time);
    ida.runSimulation(event.time, solver_data.dt_monitor);
    Log::summary() << "Applying events at " << event.time << " s\n";
    const bool discontinuity = sys.set(event.changes);
    if (ida.restartSimulation(discontinuity, solver_data.event_ic_tol) != 0)
    {
      return 1;
    }
  }
  ida.runSimulation(solver_data.tmax, solver_data.dt_monitor);

  const auto stop = std::chrono::steady_clock::now();

  sys.stopMonitor();
#ifdef GRIDKIT_ENABLE_SUNDIALS_SPARSE
  if (!solver_data.partition_costs.empty())
  {
    auto costs = nlohmann::json::array();
    for (const auto& part : ida.blockCosts())
    {
      costs.push_back({{"first", part.first}, {"fill", part.fill}, {"bytes", part.bytes}, {"solve_seconds", part.solve_seconds}});
    }
    std::ofstream out(solver_data.partition_costs);
    if (!(out << costs << '\n'))
    {
      throw std::runtime_error("Cannot write partition costs");
    }
  }
#endif

  GridKit::Testing::TestStatus status = checkErrors(solver_data);

  bool failed = status.get() != 0 || !checkOpenings(solver_data, sys);
  if (!ida.reached(solver_data.tmax))
  {
    Log::error() << "IDA stopped before the requested final time\n";
    failed = true;
  }
  for (const auto& opening : sys.openings())
  {
    Log::summary() << std::format("Opened {} phase {} at {:.17g} s\n", opening.label, opening.phase, opening.time);
  }
  Log::summary() << "Pending openings " << sys.sizeRoots() << '\n';
  Log::summary() << "Complete in " << std::chrono::duration<double>(stop - start).count() << " seconds\n";
  return failed ? 1 : 0;
}

int main(int argc, const char* argv[])
{
  try
  {
    return runApplication(argc, argv);
  }
  catch (const std::exception& error)
  {
    Log::error() << "TransientSimulation failed: " << error.what() << '\n';
  }

  return 1;
}
