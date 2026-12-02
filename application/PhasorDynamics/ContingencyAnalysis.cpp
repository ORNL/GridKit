#include <chrono>
#include <exception>
#include <filesystem>
#include <future>

#ifdef _OPENMP
#include <omp.h>
#endif

#include <GridKit/Model/PhasorDynamics/Branch/Branch.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModel.hpp>
#include <GridKit/Solver/Dynamic/Ida.hpp>
#include <GridKit/Testing/Testing.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

#include "AnalysisUtilities.hpp"

using Clock = std::chrono::high_resolution_clock;
using Dur   = std::chrono::duration<double>;

using Log = GridKit::Utilities::Logger;

using namespace AnalysisManager::Sundials;
using namespace GridKit::PhasorDynamics;
using namespace GridKit::Testing;

using scalar_type = double;
using real_type   = double;
using index_type  = size_t;

TestStatus simulate(SolverData solver_data)
{
  // Instantiate system
  SystemModel<scalar_type, index_type> sys(solver_data.model_data);
  if (!solver_data.output_file.empty())
  {
    sys.addMonitorSink({.format    = GridKit::Model::VariableMonitorFormat::CSV,
                        .file_name = solver_data.output_file.string(),
                        .layout    = solver_data.output_layout});
  }
  sys.allocate();

  // Set up simulation
  Ida<scalar_type, index_type> ida(&sys);
  ida.setTolerance(solver_data.rel_tol, solver_data.abs_tol);
  ida.setFixedStep(solver_data.dt_fixed);
  ida.setMaxSteps(solver_data.max_steps);
  ida.setMaxOrder(solver_data.max_order);
  ida.setConsistentICType(solver_data.consistent_ic_type);
  ida.configureSimulation();

  using EventType = SystemEvent::Type;

  // Initialize simulation for first run
  real_type dt_monitor = solver_data.dt_monitor;
  real_type final_time = solver_data.tmax;
  ida.initializeSimulation(0.0, false);

  for (const auto& event : solver_data.events)
  {
    // Run to event time
    ida.runSimulation(event.time, dt_monitor);

    // Set up run for event (to start at event time)
    int ret = 0;

    switch (event.type)
    {
    case EventType::FAULT_ON:
      ret = sys.getBus(event.bus)->setFault(true, event.R, event.X);
      break;
    case EventType::FAULT_OFF:
      ret = sys.getBus(event.bus)->clearFault();
      break;
    case EventType::IN_SERVICE:
      sys.getBranch(event.device)->setInService(true);
      break;
    case EventType::OUT_OF_SERVICE:
      sys.getBranch(event.device)->setInService(false);
      break;
    }

    if (ret != 0)
    {
      Log::error() << "Fault event failed for bus " << event.bus
                   << " at time " << event.time << '\n';
      return {false};
    }

    // Re-initialize simulation at event time
    ida.initializeSimulation(event.time, true);
  }

  // Run to final time
  ida.runSimulation(final_time, dt_monitor);

  // Stop the variable monitor
  sys.stopMonitor();

  return checkErrors(solver_data, false);
}

TestStatus simulateFault(std::size_t fault_id, SolverData solver_data)
{
  // Retarget fault events while preserving branch-switching events
  for (auto& event : solver_data.events)
  {
    if (event.type == SystemEvent::Type::FAULT_ON || event.type == SystemEvent::Type::FAULT_OFF)
    {
      event.bus = solver_data.model_data.bus[fault_id].bus_id;
    }
  }

  // Make distinct output files
  if (!solver_data.output_file.empty())
  {
    const auto path         = solver_data.output_file;
    solver_data.output_file = path.parent_path() / (path.stem().string() + "_" + std::to_string(fault_id) + path.extension().string());
  }

  try
  {
    return simulate(solver_data);
  }
  catch (...)
  {
    Log::warning() << "exception caught at fault id: " << fault_id << std::endl;
    return {false};
  }
}

void simulateFaultsSerial(const SolverData& solver_data, std::vector<TestStatus>& stat_vec)
{
  for (std::size_t i = 0; i < solver_data.model_data.bus.size(); ++i)
  {
    auto stat   = simulateFault(i, solver_data);
    stat_vec[i] = stat;
  }
}

#ifdef GRIDKIT_ENABLE_THREADS
void simulateFaultsAsync(const SolverData& solver_data, std::vector<TestStatus>& stat_vec)
{
  auto n_faults = solver_data.model_data.bus.size();

  std::vector<std::future<TestStatus>> futures;
  futures.reserve(n_faults);
  for (std::size_t i = 0; i < n_faults; ++i)
  {
    futures.emplace_back(
        std::async(std::launch::async, simulateFault, i, solver_data));
  }

  for (std::size_t i = 0; i < n_faults; ++i)
  {
    auto stat   = futures[i].get();
    stat_vec[i] = stat;
  }
}
#endif

#ifdef _OPENMP
void simulateFaultsOpenMP(const SolverData& solver_data, std::vector<TestStatus>& stat_vec)
{
  auto n_faults = solver_data.model_data.bus.size();
#pragma omp parallel for
  for (std::size_t i = 0; i < n_faults; ++i)
  {
    auto stat   = simulateFault(i, solver_data);
    stat_vec[i] = stat;
  }
}
#endif

int runApplication(int argc, const char* argv[])
{
  // Print summaries, such as the run time, without lowering a higher verbosity
  Log::raiseVerbosity(Log::SUMMARY);

  // Solver file
  checkCommandLine(argc, "ContingencyAnalysis");
  auto solver_data = parseSolverData(argv[1]);

  const auto start = Clock::now();

  auto faults   = solver_data.model_data.bus;
  auto stat_vec = std::vector<TestStatus>(faults.size(), true);

  // Use std::async if threads are available (so far, std::async has out-performed OpenMP)
  // Otherwise, use OpenMP if available
  // Fall back to serial if neither threads or OpenMP are available
#if defined(GRIDKIT_ENABLE_THREADS)
  simulateFaultsAsync(solver_data, stat_vec);
#elif defined(_OPENMP)
  simulateFaultsOpenMP(solver_data, stat_vec);
#else
  simulateFaultsSerial(solver_data, stat_vec);
#endif

  const auto stop = Clock::now();
  const auto dur  = std::chrono::duration<double>(stop - start);
  Log::summary() << "Complete in " << dur << "\n";

  TestStatus  status;
  std::size_t num_failed = 0;
  for (std::size_t i = 0; i < stat_vec.size(); ++i)
  {
    status *= stat_vec[i];
    if (!stat_vec[i])
    {
      num_failed++;
      Log::error() << "Simulation failed for fault: "
                   << faults[i].name << '\n';
    }
  }

  Log::summary() << "Contingency analysis simulated " << stat_vec.size()
                 << " faults to t = " << solver_data.tmax
                 << ", " << num_failed << " failed\n";
  if (solver_data.output_file.empty() || solver_data.reference_file.empty())
  {
    Log::summary() << "The solutions were not compared to a reference\n";
  }

  return status.get();
}

int main(int argc, const char* argv[])
{
  try
  {
    return runApplication(argc, argv);
  }
  catch (const std::exception& error)
  {
    Log::error() << "ContingencyAnalysis failed: " << error.what() << '\n';
  }

  return 1;
}
