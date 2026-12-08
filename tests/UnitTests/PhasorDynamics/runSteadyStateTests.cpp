#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

#include <GridKit/Model/PhasorDynamics/ComponentRegistry.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/SEXS-PTI/SexsPtiData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/GASTPTI/GastPtiData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/Tgov1/Tgov1Data.hpp>
#include <GridKit/Model/PhasorDynamics/Load/LoadZ/LoadZData.hpp>
#include <GridKit/Model/PhasorDynamics/Load/LoadZIP/LoadZIPData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalSource/ConstantSignalSourceData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalSource/FunctionSignalSourceData.hpp>
#include <GridKit/Model/PhasorDynamics/SteadyState/SteadyState.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENROU/GenrouData.hpp>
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

  /// First device of `device_class` in the case
  SteadyState::DataT::DeviceDataT& device(SteadyState::DataT& data, std::string_view device_class)
  {
    const auto it = std::ranges::find(data.devices, device_class, &SteadyState::DataT::DeviceDataT::device_class);
    if (it == data.devices.end())
    {
      throw std::invalid_argument("No device of class " + std::string(device_class));
    }
    return *it;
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
    const auto pv   = flow.solve(1e-10);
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
    const auto result  = fixed.solve(1e-10);
    success           *= equilibrium(result);
    for (size_t i = 0; i < pv.values.size(); ++i)
    {
      success *= near(result.values[i], pv.values[i]);
    }
    return success.report(__func__);
  }

  GridKit::Testing::TestOutcome tapController()
  {
    TestStatus success    = true;
    auto       data       = readCase("TapController.case.json");
    auto&      controller = device(data, "TapController");
    auto       solve      = [&](double voltage, double tap)
    {
      SteadyState flow(data);
      const auto  position  = flow.field("LTC", "tap");
      success              *= position == flow.field("TX", "tap");
      auto solution         = flow.solve(1e-10);
      success              *= near(solution.values[position], tap);
      success              *= near(solution.values[flow.bus(0, BusInitialValues::Vr)], voltage);
      success              *= near(solution.values[flow.bus(0, BusInitialValues::Vi)], 0.0);
      success              *= equilibrium(solution);
      return solution;
    };
    solve(1.02, 1.0 / 1.02);
    controller.parameters["T"]    = 180.0;
    controller.parameters["Rmax"] = 0.0002;
    auto operating_point          = solve(1.02, 1.0 / 1.02);
    controller.parameters["Vref"] = 1.20;
    solve(1.0 / 0.9, 0.9);

    // Start at the saved equilibrium and raise the target. The tap must move down.
    device(operating_point.data, "TapController").parameters["Vref"] = 1.04;
    SystemModel<double, size_t> system(operating_point.data);
    success             *= system.allocate() == 0;
    success             *= system.initialize() == 0;
    success             *= system.evaluateResidual() == 0;
    auto*      actuator  = system.getComponent(device(operating_point.data, "TapController").label());
    const auto rate      = actuator->getResidual().getData()[0];
    success             *= rate < 0 && rate >= -0.0002;
    system.updateTime(0.0, 1.0);
    // At an off-axis voltage both voltage derivatives contribute to the tap row.
    system.getBus(0)->Vi() = 0.03;
    system.evaluateResidual();
    success        *= system.evaluateJacobian() == 0;
    auto*      J    = system.getCsrJacobian();
    const auto row  = actuator->getResidualIndex(0);
    for (size_t col = 0; col < system.size(); ++col)
    {
      constexpr double step  = 1e-6;
      auto&            y     = system.y().getData()[col];
      auto&            yp    = system.yp().getData()[col];
      const auto       saved = y, derivative = yp;
      y  = saved + step;
      yp = derivative + step;
      system.evaluateResidual();
      const auto plus = actuator->getResidual().getData()[0];
      y               = saved - step;
      yp              = derivative - step;
      system.evaluateResidual();
      const auto minus = actuator->getResidual().getData()[0];
      y                = saved;
      yp               = derivative;
      double value{};
      for (auto i = J->getRowData()[row]; i < J->getRowData()[row + 1]; ++i)
        if (J->getColData()[i] == col)
          value = J->getValues()[i];
      success *= near(value, (plus - minus) / (2 * step));
    }
    return success.report(__func__);
  }

  GridKit::Testing::TestOutcome sharedBus()
  {
    TestStatus success           = true;
    auto       data              = readCase("TwoBusBasic.case.json");
    auto       second            = device(data, "Genrou");
    second.disambiguation_string = "DV2";
    second.parameters["mva"]     = 70.0;
    second.parameters["Ra"]      = 0.01;
    second.parameters["S10"]     = 0.1;
    second.parameters["S12"]     = 0.35;
    data.devices.push_back(second);

    SteadyState flow(data);
    flow.activePower("DV1", 0.6);
    flow.activePower("DV2", 0.4);
    flow.voltageMagnitude(0, 1.02);
    flow.shareReactivePower("DV1", "DV2", 0.25);
    const auto   solution = flow.solve(1e-10);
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
    TestStatus success                        = true;
    auto       data                           = readCase("TwoBusTgov1.case.json");
    device(data, "Tgov1").parameters["Trate"] = 80.0;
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

  GridKit::Testing::TestOutcome governorBoundary()
  {
    using Inputs              = Governor::Tgov1SignalInputs;
    using Outputs             = Governor::Tgov1SignalOutputs;
    auto               source = readCase("TwoBusTgov1.case.json");
    SteadyState::DataT data;
    data.signal    = source.signal;
    auto& governor = data.devices.emplace_back(device(source, "Tgov1"));
    governor.signal_inputs.clear();
    governor.parameters["Trate"]     = 80.0;
    governor.parameters["R"]         = 0.05;
    governor.parameters["Dt"]        = 0.2;
    governor.initial_values["speed"] = 0.01;

    TestStatus  success = true;
    const auto& id      = governor.disambiguation_string;
    SteadyState flow(data);
    flow.fix(flow.field(id, Outputs::pmech), 0.6);
    success *= near(flow.solve().values[flow.field(id, Inputs::pref)], 0.03808);

    SteadyState inverse(data);
    inverse.fix(inverse.field(id, Inputs::pref), 0.03808);
    success *= near(inverse.solve().values[inverse.field(id, Outputs::pmech)], 0.6);
    return success.report(__func__);
  }

  GridKit::Testing::TestOutcome gasGovernor()
  {
    auto                                  data    = readCase("TwoBusTgov1.case.json");
    const auto                            turbine = device(data, "Tgov1");
    Governor::GastPtiData<double, size_t> gas;
    gas.disambiguation_string                                 = turbine.disambiguation_string;
    gas.parameters[Governor::GastPtiParameters::Trate]        = 80.0;
    gas.signal_inputs[Governor::GastPtiSignalInputs::speed]   = turbine.signal_inputs.at("speed");
    gas.signal_outputs[Governor::GastPtiSignalOutputs::pmech] = turbine.signal_outputs.at("pmech");
    std::erase_if(data.devices, [](const auto& entry)
                  { return entry.device_class == "Tgov1"; });
    data.devices.push_back(deviceData(Governor::GASTPTI_MANIFEST, gas));

    FunctionSignalSourceData<double, size_t> source;
    source.disambiguation_string                          = "reference";
    source.parameters[FunctionSignalSourceParameters::Fr] = std::string("cos");
    source.parameters[FunctionSignalSourceParameters::Fi] = std::string("sin");
    data.devices.push_back(deviceData(FUNCTION_SIGNAL_SOURCE_MANIFEST, source));
    SteadyState flow(data);
    flow.activePower("DV1", 0.6);
    flow.voltageMagnitude(0, 1.0);
    auto       solution  = flow.solve();
    TestStatus success   = equilibrium(solution);
    success             *= near(solution.values[flow.field("reference", FunctionSignalSourceSignalOutputs::sr)], 1.0);
    success             *= near(solution.values[flow.field("reference", FunctionSignalSourceSignalOutputs::si)], 0.0);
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
      if (std::string_view(error.what()).find(expected) != std::string_view::npos)
        return true;
      std::cerr << "Expected '" << expected << "', got '" << error.what() << "'\n";
      return false;
    }
    return false;
  }

  GridKit::Testing::TestOutcome loadsAndExciter()
  {
    TestStatus success = true;
    auto       data    = readCase("TwoBusBasic.case.json");
    data.signal.push_back({"Field voltage", 0});
    data.signal.push_back({"Stabilizer voltage", 1});
    device(data, "Genrou").signal_inputs["efd"] = 0;

    Exciter::SexsPtiData<double, size_t> exciter;
    exciter.disambiguation_string                              = "EX";
    exciter.buses[Exciter::SexsPtiBuses::bus]                  = 0;
    exciter.signal_outputs[Exciter::SexsPtiSignalOutputs::efd] = 0;
    exciter.signal_inputs[Exciter::SexsPtiSignalInputs::vs]    = 1;
    using Param                                                = Exciter::SexsPtiParameters;
    exciter.parameters                                         = {{Param::Ta, 1.0}, {Param::Tb, 10.0}, {Param::Te, 0.1}, {Param::K, 100.0}, {Param::Efdmin, -3.0}, {Param::Efdmax, 5.0}};
    data.devices.push_back(deviceData(Exciter::SEXSPTI_MANIFEST, exciter));

    ConstantSignalSourceData<double, size_t> source;
    source.disambiguation_string                                 = "SRC";
    source.signal_outputs[ConstantSignalSourceSignalOutputs::sr] = 1;
    source.parameters[ConstantSignalSourceParameters::Sr]        = 0.01;
    source.initial_values[ConstantSignalSourceInitialValues::sr] = 0.02;
    data.devices.push_back(deviceData(CONSTANT_SIGNAL_SOURCE_MANIFEST, source));

    LoadZData<double, size_t> load;
    load.disambiguation_string  = "Z";
    load.buses[LoadZBuses::bus] = 0;
    load.parameters             = {{LoadZParameters::R, 2.0}, {LoadZParameters::X, 1.0}};
    data.devices.push_back(deviceData(LOADZ_MANIFEST, load));

    LoadZIPData<double, size_t> zip;
    zip.disambiguation_string    = "ZIP";
    zip.buses[LoadZIPBuses::bus] = 0;
    zip.parameters               = {{LoadZIPParameters::alphaI, 0.3}, {LoadZIPParameters::alphaP, 0.4}};
    data.devices.push_back(deviceData(LOADZIP_MANIFEST, zip));

    SteadyState flow(data);
    flow.activePower("ZIP", -0.2);
    flow.reactivePower("ZIP", -0.1);
    flow.activePower("DV1", 0.8);
    flow.voltageMagnitude(0, 1.0);
    const auto  solution  = flow.solve(1e-10);
    const auto& x         = solution.values;
    const auto  vr        = x[flow.bus(0, BusInitialValues::Vr)];
    const auto  vi        = x[flow.bus(0, BusInitialValues::Vi)];
    success              *= near(x[flow.field("Z", "ir")], -0.4 * vr - 0.2 * vi);
    success              *= near(x[flow.field("Z", "ii")], 0.2 * vr - 0.4 * vi);
    success              *= near(x[flow.field("EX", "vref")], 1.0 + x[flow.field("EX", "efd")] / 100.0 - 0.02);
    success              *= equilibrium(solution);

    device(data, "SexsPti").parameters["Efdmax"] = 0.1;
    SteadyState limited(data);
    limited.activePower("ZIP", -0.2);
    limited.reactivePower("ZIP", -0.1);
    limited.activePower("DV1", 0.8);
    limited.voltageMagnitude(0, 1.0);
    success *= rejects([&]
                       { limited.solve(); },
                       "field voltage outside");
    return success.report(__func__);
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

    device(data, "Branch").initial_values["in_service"] = false;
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
  result += tapController();
  result += sharedBus();
  result += governor();
  result += governorBoundary();
  result += gasGovernor();
  result += hierarchical();
  result += specifications();
  result += loadsAndExciter();
  return result.summary();
}
