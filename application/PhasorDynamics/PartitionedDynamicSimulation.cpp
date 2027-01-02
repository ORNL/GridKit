#include <ctime>
#include <exception>
#include <iomanip>
#include <vector>

#include <GridKit/Model/PhasorDynamics/Branch/Branch.hpp>
#include <GridKit/Model/PhasorDynamics/Partition/PartitionData.hpp>
#include <GridKit/Model/PhasorDynamics/Partition/PartitionPlacement.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModel.hpp>
#include <GridKit/Solver/Dynamic/Partitioned.hpp>
#include <GridKit/Testing/TestHelpers.hpp>
#include <GridKit/Testing/Testing.hpp>

#include "AnalysisUtilities.hpp"

using namespace AnalysisManager::Sundials;
using namespace GridKit::PhasorDynamics;
using namespace GridKit::Testing;

using scalar_type = double;
using real_type   = double;
using index_type  = size_t;

/**
 * @brief Runs a study with the partitioned DAE integrator.
 *
 * @todo Share the study loop with DynamicSimulation once that loop is generic
 * over the solver. Merge the two executables once Ida (IDAS) and Partitioned
 * (IDA) can be linked together.
 */
int runApplication(int argc, const char* argv[])
{
  // Print summaries, such as the run time, without lowering a higher verbosity
  Log::raiseVerbosity(Log::SUMMARY);

  // Study file
  checkCommandLine(argc, "PartitionedDynamicSimulation");
  auto study = parseStudyData(argv[1]);

  int ret = 0;
  if (study.dt_fixed <= 0.0)
  {
    Log::error() << "The partitioned integrator requires a positive dt_fixed\n";
    ret = 1;
  }

  if (study.partition_file.empty())
  {
    Log::error() << "The partitioned integrator requires a partition_file\n";
    ret = 1;
  }

  int exit_code = 1;
  if (ret == 0)
  {
    // Split the case into partitions by the partition file
    const PartitionData<index_type> partition = parsePartitionData(study.partition_file);
    study.model_data =
        PartitionPlacement<real_type, index_type>::apply(study.model_data, partition);

    // Instantiate system
    EventSchedule                        events;
    SystemModel<scalar_type, index_type> sys(study.model_data);
    configureEvents(study, sys, events);

    if (!study.output_file.empty())
    {
      sys.addMonitorSink({.format    = study.output_format,
                          .file_name = study.output_file.string(),
                          .delim     = study.output_delim,
                          .layout    = study.output_layout});
    }
    sys.allocate();

    // Each top-level subsystem is a partition and the remaining variables couple them
    const index_type  system_size = sys.size();
    Mask              coupling_mask(system_size, true);
    std::vector<Mask> component_masks(sys.numSubsystems(), Mask(system_size, false));

    // Each partition evaluates its own equations through its subsystem
    std::vector<GridKit::Model::Evaluator<scalar_type, index_type>*> partition_models;
    for (index_type subsystem_index = 0; subsystem_index < sys.numSubsystems(); subsystem_index++)
    {
      auto*            subsystem = sys.getSubsystem(subsystem_index);
      const index_type first     = subsystem->offset();
      const index_type last      = first + subsystem->size();
      partition_models.push_back(subsystem);
      for (index_type variable = first; variable < last; variable++)
      {
        component_masks[subsystem_index][variable] = true;
        coupling_mask[variable]                    = false;
      }
    }

    Log::warning() << "The partitioned integrator ignores max_order and consistent_ic_type\n";

    // Set up simulation
    Partitioned<scalar_type, index_type> solver(&sys, component_masks, coupling_mask, partition_models);
    solver.setTolerance(study.rel_tol, study.abs_tol);
    solver.setFixedStep(study.dt_fixed);
    solver.setMaxSteps(study.max_steps);
    solver.configureSimulation();

    // Start timer
    real_type start = static_cast<real_type>(clock());

    bool restarted = false;
    solver.initializeSimulation(0.0);
    for (const auto& [time, actions] : events.stops)
    {
      if (time > 0.0)
      {
        solver.runSimulation(time, study.dt_monitor);
      }

      for (const auto* event : actions)
      {
        applyEvent(sys, *event);
      }
      if (!actions.empty())
      {
        solver.initializeSimulation(time);
        restarted = true;
      }
    }

    real_type stop = static_cast<real_type>(clock());

    // Stop the variable monitor
    sys.stopMonitor();

    // Generate aggregate errors comparing variable output to reference solution
    TestStatus status = checkErrors(study, events.transition_times);

    // Report run time
    Log::summary() << "Complete in " << (stop - start) / CLOCKS_PER_SEC << " seconds\n";

    // Report the outcome of the integration
    PartitionedStats stats = solver.getStats();
    Log::summary() << "Partitioned integrator reached t = " << study.tmax
                   << " with " << sys.numSubsystems() << " partitions\n";
    int label_width = 30;
    int stat_width  = 12;
    Log::summary() << std::setw(label_width) << "Outer steps" << " : "
                   << std::setw(stat_width) << stats.num_steps_ << '\n';
    Log::summary() << std::setw(label_width) << "Coupling nonlinear iterations" << " : "
                   << std::setw(stat_width) << stats.num_coupling_nonlinear_iters_ << '\n';
    Log::summary() << std::setw(label_width) << "Coupling nonlinear failures" << " : "
                   << std::setw(stat_width) << stats.num_coupling_nonlinear_failures_ << '\n';
    if (restarted)
    {
      Log::summary() << "These counts cover the run after the last discrete event\n";
    }
    if (study.output_file.empty() || study.reference_file.empty())
    {
      Log::summary() << "The solution was not compared to a reference\n";
    }

    exit_code = status.get();
  }

  return exit_code;
}

int main(int argc, const char* argv[])
{
  int exit_code = 1;
  try
  {
    exit_code = runApplication(argc, argv);
  }
  catch (const std::exception& error)
  {
    Log::error() << "PartitionedDynamicSimulation failed: " << error.what() << '\n';
  }

  return exit_code;
}
