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
  if (sys.allocate() != 0)
  {
    return 1;
  }

  Ida<scalar_type, index_type> ida(&sys);
  ida.setTolerance(solver_data.rel_tol, solver_data.abs_tol);
  ida.setFixedStep(solver_data.dt_fixed);
  ida.setMaxSteps(solver_data.max_steps);
  ida.setMaxOrder(solver_data.max_order);
  // A delayed wave can be entirely algebraic, including both terminal voltages.
  ida.setSuppressAlgebraicErrors(solver_data.suppress_algebraic_errors.value_or(!sys.hasHistory()));
  ida.setJacobianUpdateThreshold(JACOBIAN_UPDATE_THRESHOLD);
  ida.setConsistentICType(solver_data.consistent_ic_type);
  // The state is consistent, so the integration starts from it as given
  if (ida.configureSimulation() != 0 || ida.initializeSimulation(0.0, false) != 0)
  {
    return 1;
  }

  real_type start = static_cast<real_type>(clock());

  // Events at one time take effect together, with one restart
  auto event = solver_data.events.cbegin();
  while (event != solver_data.events.cend())
  {
    const auto time = event->at("time").get<real_type>();

    // A step ends at the event, since an interpolated state does not satisfy the constraints
    ida.setStopTime(time);
    ida.runSimulation(time, solver_data.dt_monitor);
    bool discontinuity = false;
    do
    {
      discontinuity |= applyEvent(*event, sys);
      ++event;
    } while (event != solver_data.events.cend() && event->at("time").get<real_type>() <= time);

    // The solver restarts from the state the events have set
    if (ida.restartSimulation(time, discontinuity) != 0)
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
