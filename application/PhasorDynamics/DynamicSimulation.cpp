#include <exception>
#include <filesystem>
#include <fstream>

#include <GridKit/Model/PhasorDynamics/Branch/Branch.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Partition/PartitionData.hpp>
#include <GridKit/Model/PhasorDynamics/Partition/PartitionPlacement.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModel.hpp>
#include <GridKit/Solver/Dynamic/Ida.hpp>
#include <GridKit/Testing/TestHelpers.hpp>
#include <GridKit/Testing/Testing.hpp>

#include "AnalysisUtilities.hpp"

using namespace AnalysisManager::Sundials;
using namespace GridKit::PhasorDynamics;
using namespace GridKit::Testing;

using scalar_type = double;
using real_type   = double;
using index_type  = size_t;

int runApplication(int argc, const char* argv[])
{
  // Print summaries, such as the run time, without lowering a higher verbosity
  Log::raiseVerbosity(Log::SUMMARY);

  // Solver file
  checkCommandLine(argc, "DynamicSimulation");
  auto solver_data = parseSolverData(argv[1]);

  using EventType = SystemEvent::Type;

  for (const auto& event : solver_data.events)
  {
    if ((event.type == EventType::FAULT_ON || event.type == EventType::FAULT_OFF)
        && event.bus == GridKit::INVALID_INDEX<index_type>)
    {
      Log::error() << "Fault event at time " << event.time
                   << " requires a bus number\n";
      return 1;
    }
  }

  // Split the case into subsystems by the partition file, if any
  if (!solver_data.partition_file.empty())
  {
    const PartitionData<index_type> partition = parsePartitionData(solver_data.partition_file);
    solver_data.model_data =
        PartitionPlacement<real_type, index_type>::apply(solver_data.model_data, partition);
  }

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

  // Start timer
  real_type start = static_cast<real_type>(clock());

  // Initialize simulation for first run
  auto      dt_monitor = solver_data.dt_monitor;
  real_type final_time = solver_data.tmax;
  ida.initializeSimulation(0.0);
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
      return 1;
    }

    // Re-initialize simulation at event time
    ida.initializeSimulation(event.time);
  }

  // Run to final time
  ida.runSimulation(final_time, dt_monitor);

  real_type stop = static_cast<real_type>(clock());

  // Stop the variable monitor
  sys.stopMonitor();

  // Generate aggregate errors comparing variable output to reference solution
  TestStatus status = checkErrors(solver_data);

  // Report run time
  Log::summary() << "Complete in " << (stop - start) / CLOCKS_PER_SEC << " seconds\n";

  // Report the outcome of the integration
  Log::summary() << "IDA reached t = " << final_time << '\n';
  if (solver_data.output_file.empty() || solver_data.reference_file.empty())
  {
    Log::summary() << "The solution was not compared to a reference\n";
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
    Log::error() << "DynamicSimulation failed: " << error.what() << '\n';
  }

  return 1;
}
