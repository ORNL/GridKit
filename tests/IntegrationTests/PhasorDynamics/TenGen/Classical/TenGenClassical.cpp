/**
 * @file TenGenClassical.cpp
 * @author Adam Birchfield (abirchfield@tamu.edu)
 * @brief Example running a 10-bus system
 *
 * Simulates a 11-bus system with 10 GenClassical 2nd order generator models
 * split in two groups of five generators. The two groups are connected
 * by a high-impedance branch, which makes connection between them weak.
 * It is the same as Example_TenGen_Genrou but with simpler generator models
 *
 */
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <ctime>
#include <fstream>
#include <vector>

// #include "TenGenClassical.hpp"
#include <GridKit/Model/PhasorDynamics/ComponentLibrary.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModel.hpp>
#include <GridKit/Model/Signals/SignalConnector/SignalConnector.hpp>
#include <GridKit/Solver/Dynamic/Ida.hpp>
#include <GridKit/Testing/TestHelpers.hpp>
#include <GridKit/Testing/Testing.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

using scalar_type = double;
using real_type   = double;
using index_type  = size_t;

/// Machine data shared by the example generators
GridKit::PhasorDynamics::GenClassicalData<real_type, index_type> genData(real_type ir, real_type ii)
{
  using Parameter    = GridKit::PhasorDynamics::GenClassicalParameters;
  using InitialValue = GridKit::PhasorDynamics::GenClassicalInitialValues;

  GridKit::PhasorDynamics::GenClassicalData<real_type, index_type> data;
  data.parameters[Parameter::H]   = 3.0;
  data.parameters[Parameter::D]   = 0.1;
  data.parameters[Parameter::Ra]  = 0.0;
  data.parameters[Parameter::Xdp] = 0.2;

  data.initial_values[InitialValue::ir] = ir;
  data.initial_values[InitialValue::ii] = ii;

  return data;
}

/// Branch data with the given line and transformer parameters
GridKit::PhasorDynamics::BranchData<real_type, index_type> branchData(const real_type R,
                                                                      const real_type X,
                                                                      const real_type G,
                                                                      const real_type B,
                                                                      const real_type tap   = 1.0,
                                                                      const real_type phase = 0.0)
{
  using Parameter    = GridKit::PhasorDynamics::BranchParameters;
  using InitialValue = GridKit::PhasorDynamics::BranchInitialValues;

  GridKit::PhasorDynamics::BranchData<real_type, index_type> data;
  data.parameters[Parameter::R] = R;
  data.parameters[Parameter::X] = X;
  data.parameters[Parameter::G] = G;
  data.parameters[Parameter::B] = B;

  data.initial_values[InitialValue::tap]   = tap;
  data.initial_values[InitialValue::phase] = phase;

  return data;
}

int main()
{
  using namespace GridKit::PhasorDynamics;
  using namespace AnalysisManager::Sundials;
  using GridKit::Testing::isEqual;
  using Log = GridKit::Utilities::Logger;

  // Print summaries, such as the run time, without lowering a higher verbosity
  Log::raiseVerbosity(Log::SUMMARY);

  GridKit::Testing::TestStatus success = true;

  /* Create model parts */
  BusInfinite<scalar_type, index_type> bus1(1, 0);

  Bus<scalar_type, index_type> bus2(0.999733719609643, 0.0230757421433613);
  Bus<scalar_type, index_type> bus3(0.999047460127767, 0.0436368240395443);
  Bus<scalar_type, index_type> bus4(0.998097277498088, 0.061658775943942);
  Bus<scalar_type, index_type> bus5(0.997021447662007, 0.0771246581966912);
  Bus<scalar_type, index_type> bus6(0.946436885707683, 0.322888837484268);
  Bus<scalar_type, index_type> bus7(0.943037519659334, 0.332686393642377);
  Bus<scalar_type, index_type> bus8(0.940418229359708, 0.340019961013984);
  Bus<scalar_type, index_type> bus9(0.938638861502395, 0.344901620288291);
  Bus<scalar_type, index_type> bus10(0.937739191669114, 0.347340277548916);

  Branch<scalar_type, index_type> branch12(branchData(0.001, 0.005, 0, 0));
  branch12.getBusPorts().template get<BranchBuses::bus1>().connect(&bus1);
  branch12.getBusPorts().template get<BranchBuses::bus2>().connect(&bus2);

  Branch<scalar_type, index_type> branch23(branchData(0.001, 0.005, 0, 0));
  branch23.getBusPorts().template get<BranchBuses::bus1>().connect(&bus2);
  branch23.getBusPorts().template get<BranchBuses::bus2>().connect(&bus3);

  Branch<scalar_type, index_type> branch34(branchData(0.001, 0.005, 0, 0));
  branch34.getBusPorts().template get<BranchBuses::bus1>().connect(&bus3);
  branch34.getBusPorts().template get<BranchBuses::bus2>().connect(&bus4);

  Branch<scalar_type, index_type> branch45(branchData(0.001, 0.005, 0, 0));
  branch45.getBusPorts().template get<BranchBuses::bus1>().connect(&bus4);
  branch45.getBusPorts().template get<BranchBuses::bus2>().connect(&bus5);

  Branch<scalar_type, index_type> branch56(branchData(0.001, 0.1, 0, 0));
  branch56.getBusPorts().template get<BranchBuses::bus1>().connect(&bus5);
  branch56.getBusPorts().template get<BranchBuses::bus2>().connect(&bus6);

  Branch<scalar_type, index_type> branch67(branchData(0.001, 0.005, 0, 0));
  branch67.getBusPorts().template get<BranchBuses::bus1>().connect(&bus6);
  branch67.getBusPorts().template get<BranchBuses::bus2>().connect(&bus7);

  Branch<scalar_type, index_type> branch78(branchData(0.001, 0.005, 0, 0));
  branch78.getBusPorts().template get<BranchBuses::bus1>().connect(&bus7);
  branch78.getBusPorts().template get<BranchBuses::bus2>().connect(&bus8);

  Branch<scalar_type, index_type> branch89(branchData(0.001, 0.005, 0, 0));
  branch89.getBusPorts().template get<BranchBuses::bus1>().connect(&bus8);
  branch89.getBusPorts().template get<BranchBuses::bus2>().connect(&bus9);

  Branch<scalar_type, index_type> branch910(branchData(0.001, 0.005, 0, 0));
  branch910.getBusPorts().template get<BranchBuses::bus1>().connect(&bus9);
  branch910.getBusPorts().template get<BranchBuses::bus2>().connect(&bus10);

  // Terminal currents on system base for 0.5 p.u. active power at each machine
  GenClassical<scalar_type, index_type> gen2(genData(0.49976484171804864, 0.01595770384341209));
  gen2.getBusPorts().template get<GenClassicalBuses::bus>().connect(&bus2);

  GenClassical<scalar_type, index_type> gen3(genData(0.49842809144947964, 0.04690261553435533));
  gen3.getBusPorts().template get<GenClassicalBuses::bus>().connect(&bus3);

  GenClassical<scalar_type, index_type> gen4(genData(0.49637293341526384, 0.07414234980340456));
  gen4.getBusPorts().template get<GenClassicalBuses::bus>().connect(&bus4);

  GenClassical<scalar_type, index_type> gen5(genData(0.48050217973938014, 0.27136614463973363));
  gen5.getBusPorts().template get<GenClassicalBuses::bus>().connect(&bus5);

  GenClassical<scalar_type, index_type> gen6(genData(0.6989409828571332, -0.5001830610407554));
  gen6.getBusPorts().template get<GenClassicalBuses::bus>().connect(&bus6);

  GenClassical<scalar_type, index_type> gen7(genData(0.44384521361879553, 0.24478701922449295));
  gen7.getBusPorts().template get<GenClassicalBuses::bus>().connect(&bus7);

  GenClassical<scalar_type, index_type> gen8(genData(0.43918699713024795, 0.25581010462320447));
  gen8.getBusPorts().template get<GenClassicalBuses::bus>().connect(&bus8);

  GenClassical<scalar_type, index_type> gen9(genData(0.43599373572516564, 0.2631455781532484));
  gen9.getBusPorts().template get<GenClassicalBuses::bus>().connect(&bus9);

  GenClassical<scalar_type, index_type> gen10(genData(0.43437070180553167, 0.2668091643678834));
  gen10.getBusPorts().template get<GenClassicalBuses::bus>().connect(&bus10);

  // The reference samples the state just before each transition.
  const auto fault = [](real_type t)
  {
    constexpr real_type width = 1e-5;
    const auto          x     = std::clamp(std::min(t - 1.0, 1.1 + width - t) / width, 0.0, 1.0);
    return x * x * (3.0 - 2.0 * x);
  };
  using Output = FunctionSignalSourceSignalOutputs;
  GridKit::Signals::SignalConnector<scalar_type, index_type> signal;
  FunctionSignalSource<scalar_type, index_type>              source;
  source.setFunction(Output::sr, fault);
  source.getPorts().out[Output::sr].connect(&signal);
  bus10.getPorts().in[BusSignalInputs::fault].connect(&signal);
  success *= bus10.setFaultImpedance(0.0, 1e-5) == 0;

  GridKit::Signals::SignalConnector<scalar_type, index_type> trip;
  source.setFunction(Output::si, [](real_type t)
                     {
                       const auto x = std::clamp((t - 10.0) / 1e-3, 0.0, 1.0);
                       return x * x * (3.0 - 2.0 * x); });
  source.getPorts().out[Output::si].connect(&trip);
  branch56.getPorts().in[BranchSignalInputs::trip1].connect(&trip);
  branch56.getPorts().in[BranchSignalInputs::trip2].connect(&trip);

  /* Connect everything together */
  SystemModel<scalar_type, index_type> sys;

  sys.addBus(&bus1);
  sys.addBus(&bus2);
  sys.addBus(&bus3);
  sys.addBus(&bus4);
  sys.addBus(&bus5);
  sys.addBus(&bus6);
  sys.addBus(&bus7);
  sys.addBus(&bus8);
  sys.addBus(&bus9);
  sys.addBus(&bus10);
  sys.addComponent(&branch12);
  sys.addComponent(&branch23);
  sys.addComponent(&branch34);
  sys.addComponent(&branch45);
  sys.addComponent(&branch56);
  sys.addComponent(&branch67);
  sys.addComponent(&branch78);
  sys.addComponent(&branch89);
  sys.addComponent(&branch910);
  sys.addComponent(&gen2);
  sys.addComponent(&gen3);
  sys.addComponent(&gen4);
  sys.addComponent(&gen5);
  sys.addComponent(&gen6);
  sys.addComponent(&gen7);
  sys.addComponent(&gen8);
  sys.addComponent(&gen9);
  sys.addComponent(&gen10);
  sys.addComponent(&source);
  sys.allocate();

  real_type dt = 1.0 / 4.0 / 60.0;

  // Uncomment code below to print output to a file:
  std::ofstream fileout;
  fileout.open("TenGenClassical_results.csv");
  std::ostream& out = fileout;

  // Create header for the CSV output file
  out << "t,";
  for (size_t i = 0; i < 9; ++i)
  {
    out << "v" << i + 2 << ",";
  }
  for (size_t i = 0; i < 9; ++i)
  {
    out << "omega" << i + 2 << ",";
  }
  for (size_t i = 0; i < 9; ++i)
  {
    out << "delta" << i + 2 << ",";
  }
  out << "\n";

  auto output_cb = [&](real_type t)
  {
    const auto* yval = sys.y().getData();

    // Output time
    out << t << ",";

    // Output voltage magnitudes on buses
    for (size_t i = 0; i < 9; ++i)
    {
      out << std::sqrt(yval[2 * i] * yval[2 * i]
                       + yval[2 * i + 1] * yval[2 * i + 1])
          << ",";
    }

    // Output generator frequencies
    for (size_t i = 0; i < 9; ++i)
    {
      // 18 is offset for variables of 9 buses.
      // Each generator has 5 variables.
      // We are outputting second variables of each generator.
      out << yval[18 + 5 * i + 1] << ",";
    }

    // Output generator angles
    for (size_t i = 0; i < 9; ++i)
    {
      // 18 is offset for variables of 9 buses.
      // Each generator has 5 variables.
      // We are outputting first variables of each generator.
      out << yval[18 + 5 * i] << ",";
    }
    out << "\n";
  };

  // Set up simulation
  Ida<scalar_type, index_type> ida(&sys);
  ida.configureSimulation();

  // Run simulation, output each `dt` interval
  real_type start = static_cast<real_type>(clock());
  ida.initializeSimulation(0.0, false);

  const auto*                  y = sys.y().getData();
  const std::vector<real_type> initial(y, y + sys.y().getSize());

  // Run for 1s and check that the initial operating point is preserved.
  ida.setStopTime(1.0);
  ida.runSimulation(1.0, dt, output_cb);
  y = sys.y().getData();
  for (index_type i = 0; i < sys.y().getSize(); ++i)
  {
    success *= isEqual(y[i], initial[i], 1e-4);
  }

  // Run to the start of fault clearing.
  ida.setStopTime(1.1);
  ida.runSimulation(1.1, dt, output_cb);

  // Pm = 0.5 pu, H = 3 s; neglect electrical output and damping during the fault.
  using Variable               = GenClassicalInternalVariables;
  const auto      omega_index  = static_cast<index_type>(Variable::OMEGA);
  const real_type omega_ref    = std::sqrt(1.0 + 0.5 * 0.1 / 3.0) - 1.0;
  success                     *= std::hypot(bus10.Vr(), bus10.Vi()) < 1e-3;
  success                     *= isEqual(gen10.y().getData()[omega_index], omega_ref, 5e-5);

  // Run through recovery.
  ida.setStopTime(10.0);
  ida.runSimulation(10.0, dt, output_cb);
  real_type stop = static_cast<real_type>(clock());

  // Voltage should recover to within 2% of its initial magnitude.
  const real_type voltage  = std::hypot(bus10.Vr(), bus10.Vi());
  success                 *= std::abs(voltage - 1.0) < 0.02;

  fileout.close();

  Log::summary() << "Complete in " << (stop - start) / CLOCKS_PER_SEC << " seconds\n";

  auto error_set = GridKit::Testing::compareCSV(
      "TenGenClassical_results.csv",
      "reference/TenGenClassical.ref.csv",
      GridKit::Testing::ErrorType::ABSOLUTE);
  error_set->display();
  // The legacy reference differs from a converged solution by about 0.4 mrad.
  for (const auto& error : error_set->var_errors)
  {
    const real_type tolerance  = error.label.starts_with("delta") ? 5e-4 : 2.6e-4;
    success                   *= error.max_value < tolerance;
  }

  // Check that the generator-supported island remains solvable.
  ida.setStopTime(10.0005);
  ida.runSimulation(10.0005);
  success *= isEqual(trip.read(), 0.5, 1e-10);
  success *= ida.runSimulation(10.1) == 0;
  success *= isEqual(trip.read(), 1.0);
  success *= sys.evaluateResidual() == 0;
  // Check algebraic consistency at the output time; IDA controls differential solution error.
  for (index_type i = 0; i < sys.size(); ++i)
  {
    success *= std::isfinite(sys.getResidual().getData()[i]);
    if (!sys.tag()[i])
    {
      success *= isEqual(sys.getResidual().getData()[i], real_type{0.0}, 1e-5);
    }
  }

  return success.report("TenGenClassical");
}
