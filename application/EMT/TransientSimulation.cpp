/**
 * @file TransientSimulation.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT transient simulation of a solver file.
 */

#include <chrono>
#include <cstdlib>
#include <exception>

#include <GridKit/Model/EMT/CaseReader.hpp>
#include <GridKit/Model/EMT/SystemModel.hpp>
#include <GridKit/Solver/Dynamic/Ida.hpp>

#include "AnalysisUtilities.hpp"
#ifdef GRIDKIT_ENABLE_MPI
#include "Partitions.hpp"
#include "SimulationSummary.hpp"
#endif

using namespace AnalysisManager::Sundials;
using namespace GridKit::EMT;

using scalar_type = double;
using real_type   = double;
using index_type  = size_t;

/// Relative change of the BDF coefficient at which the Newton matrix is refreshed
static constexpr real_type JACOBIAN_UPDATE_THRESHOLD = 0.1;

int runApplication(int argc, const char* argv[])
{
  using Clock = std::chrono::steady_clock;
#ifdef GRIDKIT_ENABLE_MPI
  const auto begin = Clock::now();
#endif
  Log::raiseVerbosity(Log::SUMMARY);

  checkCommandLine(argc, "TransientSimulation");
  auto solver_data = parseSolverData(argv[1]);

  std::unique_ptr<CaseReader> reader;
  SystemModelData<>           header;
  const bool                  distributed = !solver_data.partition_file.empty();
#ifdef GRIDKIT_ENABLE_MPI
  std::unique_ptr<Partitions>                  parts;
  std::unique_ptr<GridKit::Parallel::Exchange> exchange;
#endif
  int rank = 0;
  if (distributed)
  {
#ifdef GRIDKIT_ENABLE_MPI
    int provided = 0;
    if (MPI_Init_thread(nullptr, nullptr, MPI_THREAD_FUNNELED, &provided) != MPI_SUCCESS || provided < MPI_THREAD_FUNNELED)
    {
      throw std::runtime_error("MPI thread support is insufficient");
    }
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    parts = std::make_unique<Partitions>(solver_data.partition_file, MPI_COMM_WORLD, solver_data.monitors);
    parts->qualify(solver_data.output_file);
    parts->qualify(solver_data.reference_file);
    parts->qualify(solver_data.partition_costs);
    header = parts->header();
    if (!solver_data.interface_buses.empty())
    {
      throw std::invalid_argument("Declare distributed interface buses in the partition file");
    }
#else
    throw std::runtime_error("A partition file requires GridKit_ENABLE_MPI");
#endif
  }
  else
  {
    for (auto name : {"PMI_SIZE", "OMPI_COMM_WORLD_SIZE", "PMIX_UNIV_SIZE"})
    {
      if (auto* count = std::getenv(name); count && std::atoi(count) > 1)
      {
        throw std::invalid_argument("MPI execution requires a partition_file");
      }
    }
    reader = std::make_unique<CaseReader>(solver_data.system_model_file, solver_data.state_file);
    header = reader->header();
  }
  using System = SystemModel<scalar_type, index_type>;
  System     sys(header, System::Network::compact);
  bool       selected = std::ranges::any_of(header.bus, [](const auto& bus)
                                      { return !bus.monitored_variables.empty(); });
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
#ifdef GRIDKIT_ENABLE_MPI
  if (parts)
    parts->read(sys, append);
  else
#endif
  {
    SystemModelData<> group;
    while (reader->read(group))
      append(group);
    reader.reset();
    sys.releaseBuses(solver_data.interface_buses);
  }
#ifdef GRIDKIT_ENABLE_MPI
  if (distributed)
    MPI_Allreduce(MPI_IN_PLACE, &selected, 1, MPI_C_BOOL, MPI_LOR, MPI_COMM_WORLD);
#endif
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
#ifdef GRIDKIT_ENABLE_MPI
  const auto loaded = Clock::now();
#endif
  if (sys.allocate() != 0)
  {
    return 1;
  }

  bool history = sys.hasHistory();
#ifdef GRIDKIT_ENABLE_MPI
  const auto assembled = Clock::now();
  if (parts)
  {
    exchange = parts->connect(sys, solver_data);
    history  = exchange->any(history);
    if (solver_data.partition_costs.empty())
    {
      parts.reset();
    }
  }
  Ida<scalar_type, index_type> ida(&sys, exchange.get());
#else
  Ida<scalar_type, index_type> ida(&sys);
#endif

  // Every rank stops at each event time, even if all changes are remote.
  const auto remote = [&](const System::InputChange& change)
  {
    if (!solver_data.event_labels.at(change.label).empty())
    {
      return false;
    }
    if (!distributed)
    {
      throw std::invalid_argument("Unknown event device " + change.label);
    }
    return true;
  };
  for (auto& event : solver_data.events)
  {
    std::erase_if(event.changes, remote);
    for (auto& change : event.changes)
    {
      change.label = solver_data.event_labels.at(change.label);
    }
  }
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
  ida.setStepTrace(rank == 0 && solver_data.trace_steps);
  ida.setTolerance(solver_data.rel_tol, solver_data.abs_tol);
  ida.setFixedStep(solver_data.dt_fixed);
  ida.setMaxSteps(solver_data.max_steps);
  ida.setMaxOrder(solver_data.max_order);
  // The waves of a line are algebraic, and so can be the voltages at its ends
  ida.setSuppressAlgebraicErrors(solver_data.suppress_algebraic_errors.value_or(!history));
  ida.setJacobianUpdateThreshold(JACOBIAN_UPDATE_THRESHOLD);
  ida.setConsistentICType(solver_data.consistent_ic_type);
  // The state is consistent, so the integration starts from it as given
  if (ida.configureSimulation() != 0 || ida.initializeSimulation(0.0, false) != 0)
  {
    return 1;
  }

  const auto start = Clock::now();

  for (const auto& event : solver_data.events)
  {
    // End a step at the event so the algebraic constraints hold there.
    ida.setStopTime(event.time);
    ida.runSimulation(event.time, solver_data.dt_monitor);
    if (rank == 0)
      Log::summary() << "Applying events at " << event.time << " s\n";
    bool discontinuity = sys.set(event.changes);
#ifdef GRIDKIT_ENABLE_MPI
    if (exchange)
      discontinuity = exchange->any(discontinuity);
#endif
    if (ida.restartSimulation(discontinuity, solver_data.event_ic_tol) != 0)
    {
      return 1;
    }
  }
  ida.runSimulation(solver_data.tmax, solver_data.dt_monitor);

  const auto stop = Clock::now();

  sys.stopMonitor();
#ifdef GRIDKIT_ENABLE_SUNDIALS_SPARSE
  if (!solver_data.partition_costs.empty())
  {
    auto costs = nlohmann::json::array();
    for (const auto& part : ida.blockCosts())
    {
      costs.push_back({{"first", part.first}, {"fill", part.fill}, {"bytes", part.bytes}, {"solve_seconds", part.solve_seconds}});
#ifdef GRIDKIT_ENABLE_MPI
      if (parts)
      {
        costs.back()["system_model_file"] = parts->file(static_cast<size_t>(part.first)).string();
      }
#endif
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
  auto   pending = sys.sizeRoots();
  double elapsed = std::chrono::duration<double>(stop - start).count();
#ifdef GRIDKIT_ENABLE_MPI
  if (exchange)
  {
    using Seconds = std::chrono::duration<double>;
    SimulationSummary summary{pending, Seconds(start - begin).count(), elapsed, Seconds(loaded - begin).count(), Seconds(assembled - loaded).count(), Seconds(start - assembled).count(), ida.icSeconds()};
    summary.reduce(exchange->comm(), rank);
    pending = summary.pending;
    elapsed = summary.integration;
#ifdef GRIDKIT_ENABLE_SUNDIALS_SPARSE
    if (solver_data.block_klu)
      reportKlu(exchange->comm(), rank, ida);
#endif
    failed = exchange->any(failed);
  }
#endif
  if (rank == 0)
  {
    Log::summary() << ida.getStats().report() << '\n';
    Log::summary() << "Pending openings " << pending << '\n';
    if (!failed)
      Log::summary() << "Reached " << solver_data.tmax << " s. Integration took " << elapsed << " seconds\n";
  }
  return failed ? 1 : 0;
}

int main(int argc, const char* argv[])
{
  try
  {
    int status = runApplication(argc, argv);
#ifdef GRIDKIT_ENABLE_MPI
    int active = 0;
    MPI_Initialized(&active);
    if (active)
    {
      if (status)
      {
        MPI_Abort(MPI_COMM_WORLD, status);
      }
      MPI_Finalize();
    }
#endif
    return status;
  }
  catch (const std::exception& error)
  {
    Log::error() << "TransientSimulation failed: " << error.what() << '\n';
#ifdef GRIDKIT_ENABLE_MPI
    int active = 0;
    MPI_Initialized(&active);
    if (active)
    {
      MPI_Abort(MPI_COMM_WORLD, 1);
    }
#endif
  }

  return 1;
}
