#include <exception>
#include <filesystem>
#include <fstream>
#include <memory>

#include <GridKit/Model/Gas/SystemModel.hpp>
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

  // Study file
  checkCommandLine(argc, "DynamicSimulation");
  auto study = parseStudyOptions(argv[1]);
  auto data  = GridKit::Gas::parseCoupledSystemModelData(study.system_model_file);
  if (!study.state_file.empty())
  {
    applyState(study.state_file, data);
  }
  else if (!data.gas)
  {
    Log::summary() << "No state_file supplied. Using model defaults for initialization "
                      "(bus voltage Vr=1, Vi=0 and branch tap=1, phase=0).\n";
  }
  configureOutput(study, data.electrical);

  using EventType = SystemEvent::Type;

  for (const auto& event : study.events)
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
  if (!study.partition_file.empty())
  {
    if (data.gas)
    {
      throw std::invalid_argument("partition_file requires an electrical case");
    }
    const PartitionData<index_type> partition = parsePartitionData(study.partition_file);
    data.electrical =
        PartitionPlacement<real_type, index_type>::apply(data.electrical, partition);
  }

  // Instantiate system
  using SystemT = SystemModel<scalar_type, index_type>;
  std::unique_ptr<SystemT> system;
  if (!data.gas)
  {
    system = std::make_unique<SystemT>(data.electrical);
  }
  else
  {
    system = std::make_unique<GridKit::Gas::SystemModel<scalar_type, index_type>>(data);
  }
  auto& sys = *system;
  if (sys.allocate() != 0)
  {
    return 1;
  }

  // Set up simulation
  Ida<scalar_type, index_type> ida(&sys);
  ida.setTolerance(study.rel_tol, study.abs_tol);
  ida.setFixedStep(study.dt_fixed);
  ida.setMaxSteps(study.max_steps);
  ida.setMaxOrder(study.max_order);
  ida.setConsistentICType(study.consistent_ic_type);
  ida.configureSimulation();

  // Start timer
  real_type start = static_cast<real_type>(clock());

  // Initialize simulation for first run
  auto      dt_monitor = study.dt_monitor;
  real_type final_time = study.tmax;
  ida.initializeSimulation(0.0);
  for (const auto& event : study.events)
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
    case EventType::SET_SIGNAL:
      ret = setSignal(sys, event);
      break;
    }

    if (ret != 0)
    {
      Log::error() << "Event failed for " << (event.device.empty() ? std::to_string(event.bus) : event.device)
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
  TestStatus status = checkErrors(study);

  // Report run time
  Log::summary() << "Complete in " << (stop - start) / CLOCKS_PER_SEC << " seconds\n";

  // Report the outcome of the integration
  Log::summary() << "IDA reached t = " << final_time << '\n';
  if (study.output_file.empty() || study.reference_file.empty())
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
