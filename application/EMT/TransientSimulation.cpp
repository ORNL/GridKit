/**
 * @file TransientSimulation.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT transient simulation of a solver file.
 */

#include <ctime>
#include <exception>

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

  SystemModel<scalar_type, index_type> sys(solver_data.model_data);
  sys.applyState(parseState(solver_data.state_file));
  if (!solver_data.output_file.empty())
  {
    const GridKit::Model::MonitorSpec output{
        .sink     = {GridKit::Model::VariableMonitorFormat::CSV, solver_data.output_file.string(), ",", solver_data.output_layout},
        .monitors = solver_data.monitors};
    if (sys.addMonitorSink(output) != 0)
    {
      return 1;
    }
  }
  if (sys.allocate() != 0)
  {
    return 1;
  }
  if (!solver_data.output_file.empty() && !sys.monitoring())
  {
    throw std::invalid_argument("An output file requires at least one selected monitor");
  }

  Ida<scalar_type, index_type> ida(&sys);
  ida.setTolerance(solver_data.rel_tol, solver_data.abs_tol);
  ida.setFixedStep(solver_data.dt_fixed);
  ida.setMaxSteps(solver_data.max_steps);
  ida.setMaxOrder(solver_data.max_order);
  ida.setSuppressAlgebraicErrors(solver_data.suppress_algebraic_errors);
  ida.setJacobianUpdateThreshold(JACOBIAN_UPDATE_THRESHOLD);
  ida.setConsistentICType(solver_data.consistent_ic_type);
  // The state is consistent, so the integration starts from it as given
  if (ida.configureSimulation() != 0 || ida.initializeSimulation(0.0, false) != 0)
  {
    return 1;
  }

  real_type start = static_cast<real_type>(clock());

  for (const auto& event : solver_data.events)
  {
    // End a step at the event so the algebraic constraints hold there.
    ida.setStopTime(event.time);
    ida.runSimulation(event.time, solver_data.dt_monitor);
    const bool discontinuity = sys.set(event.changes);
    if (ida.restartSimulation(discontinuity) != 0)
    {
      return 1;
    }
  }
  ida.runSimulation(solver_data.tmax, solver_data.dt_monitor);

  real_type stop = static_cast<real_type>(clock());

  sys.stopMonitor();

  GridKit::Testing::TestStatus status = checkErrors(solver_data);

  Log::summary() << "Complete in " << (stop - start) / CLOCKS_PER_SEC << " seconds\n";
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
    Log::error() << "TransientSimulation failed: " << error.what() << '\n';
  }

  return 1;
}
