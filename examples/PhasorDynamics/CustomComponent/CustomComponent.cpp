/**
 * @file CustomComponent.cpp
 * @brief Add a component model to the registry and simulate a case with it
 */

#include <GridKit/Model/PhasorDynamics/ComponentRegistry.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModel.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModelData.hpp>
#include <GridKit/Solver/Dynamic/Ida.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

#include "DroopGovernor.hpp"

using namespace GridKit::PhasorDynamics;
using AnalysisManager::Sundials::Ida;
using GridKit::Example::DROOP_GOVERNOR_MANIFEST;
using GridKit::Example::DroopGovernor;
using GridKit::Example::DroopGovernorData;
using Log = GridKit::Utilities::Logger;

constexpr size_t MACHINE_BUS   = 0;
constexpr size_t PMECH_SIGNAL  = 1;
constexpr double FAULT_R       = 0.0;
constexpr double FAULT_X       = 1.0e-3;
constexpr double CLEARING_TIME = 0.1;
constexpr double FINAL_TIME    = 5.0;

int main()
{
  Log::raiseVerbosity(Log::SUMMARY);

  // Add the model before the case is parsed
  auto& registry = ComponentRegistry<double, size_t>::instance();
  registry.add<DroopGovernor, DroopGovernorData>(DROOP_GOVERNOR_MANIFEST);

  // The case names the device class "DroopGovernor"
  auto data = parseSystemModelData("CustomComponent.case.json");
  applyState("CustomComponent.state.json", data);

  SystemModel<double, size_t> system(data);
  system.allocate();

  Ida<double, size_t> ida(&system);
  ida.configureSimulation();

  // Fault at the machine bus
  system.getBus(MACHINE_BUS)->setFault(true, FAULT_R, FAULT_X);
  ida.initializeSimulation(0.0);
  ida.runSimulation(CLEARING_TIME);

  // Response of the governor after the fault is cleared
  system.getBus(MACHINE_BUS)->clearFault();
  ida.initializeSimulation(CLEARING_TIME);
  ida.runSimulation(FINAL_TIME);

  const double pmech = system.getSignalConnector(PMECH_SIGNAL)->read();
  Log::summary() << "Mechanical power at " << FINAL_TIME << " s is " << pmech
                 << " p.u.\n";

  return 0;
}
