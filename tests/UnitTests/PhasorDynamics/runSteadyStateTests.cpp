#include <cmath>
#include <iostream>
#include <stdexcept>

#include <GridKit/Model/PhasorDynamics/SteadyState/SteadyState.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModel.hpp>
#include <GridKit/Testing/Testing.hpp>

using namespace GridKit::PhasorDynamics;
using GridKit::Testing::TestStatus;

namespace
{
  SteadyState::DataT readCase(const std::string& name)
  {
    auto data = parseSystemModelData(std::filesystem::path{name});
    data.monitor_sink.clear();
    return data;
  }

  bool near(double a, double b)
  {
    return std::abs(a - b) < 1e-8;
  }

  bool equilibrium(const SteadyState::Solution& solution)
  {
    SystemModel<double, size_t> system(solution.data);
    if (system.allocate() || system.initialize() || system.evaluateResidual())
    {
      return false;
    }
    for (size_t i = 0; i < system.size(); ++i)
    {
      if (!near(system.yp().getData()[i], 0.0) || !near(system.getResidual().getData()[i], 0.0))
      {
        return false;
      }
    }
    return true;
  }

  GridKit::Testing::TestOutcome twoBus()
  {
    TestStatus  success = true;
    const auto  data    = readCase("TwoBusBasic.case.json");
    SteadyState flow(data);
    flow.activePower("DV1", 1.0);
    flow.voltageMagnitude(0, 1.0);
    const auto pv   = flow.solve();
    const auto efd  = flow.field("DV1", GenrouSignalInputs::efd);
    const auto pm   = flow.field("DV1", GenrouSignalInputs::pmech);
    success        *= near(pv.values[efd], 1.9140319991);
    success        *= near(pv.values[pm], 1.0);
    success        *= near(pv.values[flow.bus(0, BusInitialValues::Vr)], std::sqrt(0.99));
    success        *= near(pv.values[flow.bus(0, BusInitialValues::Vi)], 0.1);
    success        *= equilibrium(pv);

    SteadyState fixed(data);
    fixed.fix(fixed.field("DV1", GenrouSignalInputs::efd), pv.values[efd]);
    fixed.fix(fixed.field("DV1", GenrouSignalInputs::pmech), pv.values[pm]);
    const auto result  = fixed.solve();
    success           *= equilibrium(result);
    for (size_t i = 0; i < pv.values.size(); ++i)
    {
      success *= near(result.values[i], pv.values[i]);
    }
    return success.report(__func__);
  }

  GridKit::Testing::TestOutcome sharedBus()
  {
    TestStatus success                       = true;
    auto       data                          = readCase("TwoBusBasic.case.json");
    auto       second                        = data.genrou.front();
    second.disambiguation_string             = "DV2";
    second.parameters[GenrouParameters::mva] = 70.0;
    second.parameters[GenrouParameters::Ra]  = 0.01;
    second.parameters[GenrouParameters::S10] = 0.1;
    second.parameters[GenrouParameters::S12] = 0.35;
    data.genrou.push_back(second);

    SteadyState flow(data);
    flow.activePower("DV1", 0.6);
    flow.activePower("DV2", 0.4);
    flow.voltageMagnitude(0, 1.02);
    flow.shareReactivePower("DV1", "DV2", 0.25);
    const auto   solution = flow.solve();
    const auto&  x        = solution.values;
    const double vr = x[flow.bus(0, BusInitialValues::Vr)], vi = x[flow.bus(0, BusInitialValues::Vi)];
    const double ir = x[flow.field("DV2", "ir")], ii = x[flow.field("DV2", "ii")];
    const double q1  = vi * x[flow.field("DV1", "ir")] - vr * x[flow.field("DV1", "ii")];
    const double q2  = vi * ir - vr * ii;
    success         *= near(3 * q1, q2);
    success         *= near(vr * ir + vi * ii, 0.4);
    success         *= near(x[flow.field("DV2", "pmech")], 0.4 + 0.01 * (ir * ir + ii * ii) / 0.7);
    success         *= equilibrium(solution);
    return success.report(__func__);
  }

  GridKit::Testing::TestOutcome governor()
  {
    TestStatus success                                            = true;
    auto       data                                               = readCase("TwoBusTgov1.case.json");
    data.gov.front().parameters[Governor::Tgov1Parameters::Trate] = 80.0;
    SteadyState flow(data);
    success *= flow.field("DV1", "pmech") == flow.field("DV2", "pmech");
    success *= flow.field("DV1", "speed") == flow.field("DV2", "speed");
    flow.fix(flow.field("DV2", Governor::Tgov1SignalInputs::pref), 0.03);
    flow.voltageMagnitude(0, 1.0);
    const auto solution  = flow.solve();
    success             *= near(solution.values[flow.field("DV1", "pmech")], 0.6);
    success             *= equilibrium(solution);
    return success.report(__func__);
  }

  GridKit::Testing::TestOutcome hierarchical()
  {
    TestStatus         success = true;
    auto               child   = readCase("TwoBusTgov1.case.json");
    SteadyState::DataT top;
    top.bus.push_back(child.bus.back());
    child.bus.pop_back();
    child.id    = "plant";
    child.level = 1;
    top.subsystems.push_back(child);

    SteadyState flow(top);
    flow.activePower("DV1", 0.75);
    flow.voltageMagnitude(0, 1.0);
    const auto solution  = flow.solve();
    success             *= near(solution.values[flow.field("DV2", "pmech")], 0.75);
    success             *= near(solution.values[flow.field("DV2", "pref")], 0.0375);
    success             *= equilibrium(solution);
    return success.report(__func__);
  }

  template <class Function>
  bool rejects(Function run, std::string_view expected)
  {
    try
    {
      run();
    }
    catch (const std::exception& error)
    {
      return std::string_view(error.what()).find(expected) != std::string_view::npos;
    }
    return false;
  }

  GridKit::Testing::TestOutcome specifications()
  {
    TestStatus  success = true;
    auto        data    = readCase("TwoBusTgov1.case.json");
    SteadyState flow(data);
    success *= rejects([&]
                       { flow.solve(); },
                       "Missing steady-state specification");
    flow.fix(flow.field("DV2", "pmech"), 0.5);
    success *= rejects([&]
                       { flow.fix(flow.field("DV1", "pmech"), 0.6); },
                       "conflicting");
    flow.fix(flow.field("DV1", "speed"), 0.1);
    success *= rejects([&]
                       { flow.solve(); },
                       "Specified values violate");
    SteadyState overloaded(data);
    overloaded.activePower("DV1", 1.2);
    overloaded.voltageMagnitude(0, 1.0);
    success *= rejects([&]
                       { overloaded.solve(); },
                       "valve position");

    // With zero armature resistance, fixing pmech and terminal p gives the
    // same dispatch twice. A warm start can already satisfy every residual.
    SteadyState pv(data);
    pv.activePower("DV1", 0.7);
    pv.voltageMagnitude(0, 1.0);
    SteadyState redundant(pv.solve().data);
    redundant.activePower("DV1", 0.7);
    redundant.fix(redundant.field("DV1", "pmech"), 0.7);
    success *= rejects([&]
                       { redundant.solve(); },
                       "Singular steady-state Jacobian");

    data.branch.front().initial_values[BranchInitialValues::in_service] = false;
    SteadyState island(data);
    success *= rejects([&]
                       { island.solve(); },
                       "angle reference");
    island.voltageMagnitude(0, 1.0);
    island.voltageAngle(0, 0.0);
    const auto separated  = island.solve();
    success              *= near(separated.values[island.field("BR1", "ir1")], 0.0);
    success              *= near(separated.values[island.field("DV1", "pmech")], 0.0);
    success              *= equilibrium(separated);
    return success.report(__func__);
  }
} // namespace

int main()
{
  GridKit::Testing::TestingResults result;
  result += twoBus();
  result += sharedBus();
  result += governor();
  result += hierarchical();
  result += specifications();
  return result.summary();
}
