/**
 * @file runGasLoadTests.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 */

#include <cmath>
#include <sstream>

#include <GridKit/Definitions.hpp>
#include <GridKit/Model/PhasorDynamics/Gas/GasBus/GasBus.hpp>
#include <GridKit/Model/PhasorDynamics/Gas/GasLoad/GasLoad.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/GGOV1/Ggov1.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModel.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModelDataJSONParser.hpp>
#include <GridKit/Model/VariableMonitorController.hpp>
#include <GridKit/Testing/Testing.hpp>
#include <GridKit/Testing/Tokenizer.hpp>
#include <GridKit/Utilities/MapFromCsr.hpp>

namespace
{
  using namespace GridKit;
  using namespace GridKit::PhasorDynamics;
  using namespace GridKit::PhasorDynamics::Gas;
  using namespace GridKit::Testing;

  TestOutcome configuration()
  {
    GasBus<double, size_t>      bus(GasBusData<double, size_t>{});
    GasLoadData<double, size_t> data;
    SignalNode<double, size_t>  node;
    double                      pmech     = 0.8;
    size_t                      column    = 0;
    data.parameters[GasLoadParameters::H] = 8.0356;

    GasLoad<double, size_t> load(&bus, data);
    TestStatus              success = !load.verify().passed();
    load.getPorts().in[GasLoadSignalInputs::pmech].connect(&node);
    success *= !load.verify().passed();
    node.link(&pmech, &column);
    success *= load.verify().passed();
    load.getPorts().in[GasLoadSignalInputs::qfuel].connect(&node);
    success *= !load.verify().passed();

    GasLoad<double, size_t> missing_bus(nullptr, data);
    missing_bus.getPorts().in[GasLoadSignalInputs::pmech].connect(&node);
    success *= !missing_bus.verify().passed();

    data.parameters.clear();
    GasLoad<double, size_t> missing_rate(&bus, data);
    missing_rate.getPorts().in[GasLoadSignalInputs::pmech].connect(&node);
    success *= !missing_rate.verify().passed();

    data.parameters[GasLoadParameters::H] = -1.0;
    GasLoad<double, size_t> negative_rate(&bus, data);
    negative_rate.getPorts().in[GasLoadSignalInputs::pmech].connect(&node);
    success *= !negative_rate.verify().passed();

    return success.report(__func__);
  }

  SystemModelData<double, size_t> coupledCase()
  {
    SystemModelData<double, size_t> data;
    parseSystemContents(json::parse(R"({
      "buses": [
        {"number": 1, "name": "Generator", "class": "BusInfinite", "params": {}},
        {"number": 2, "name": "Junction", "class": "GasBus"},
        {"number": 3, "name": "Supply", "class": "GasBusInfinite"}
      ],
      "signals": [{"signal_id": 1, "name": "Mechanical power"}, {"signal_id": 2, "name": "Constant load"}],
      "devices": [
        {"class": "GenClassical", "id": "G", "ports": {"bus": 1, "pmech": 1}, "params": {"mva": 125}},
        {"class": "Ggov1", "id": "Governor", "ports": {"pmech": 1}, "params": {"Trate": 200, "Rselect": 0}},
        {"class": "GasLoad", "id": "T", "ports": {"bus": 2, "pmech": 1}, "params": {"H": 8.0356}, "mon": ["q"]},
        {"class": "GasLoad", "id": "C", "ports": {"bus": 2, "pmech": 2}, "params": {"H": 8.0356}},
        {"class": "GasLoad", "id": "F", "ports": {"bus": 3, "pmech": 1}, "params": {"H": 8.0356}},
        {"class": "ConstantSignalSource", "id": "S", "ports": {"sr": 2}, "params": {"Sr": 0.4}}
      ]
    })"),
                        data);
    applyState(json::parse(R"({
      "buses": {"1": {"Vr": 1, "Vi": 0}, "2": {"p": 5.0e6, "q": 6}, "3": {"p": 5.0e6}},
      "devices": {"G": {"ir": 0.8, "ii": 0}}
    })"),
               data);
    return data;
  }

  TestOutcome coupledResidual()
  {
    const auto                  data = coupledCase();
    SystemModel<double, size_t> system(data);
    system.allocate();
    system.initialize();

    auto*      bus      = system.getGasBus(2);
    auto*      fixed    = system.getGasBus(3);
    auto*      pmech    = system.getSignalNode(1);
    auto*      load     = system.getComponent("GasLoad_T");
    TestStatus success  = load->size() == 0 && !load->getMonitor()->empty();
    success            *= std::abs(pmech->read() - 0.8) < 1.0e-12;

    double                                   time = 0.0;
    Model::VariableMonitorController<double> monitor(time);
    std::stringstream                        output;
    monitor.addMonitor(load->getMonitor());
    monitor.addSink({Model::VariableMonitorFormat::CSV}, output);
    monitor.print();
    const auto values  = Tokenizer<double>(output.str(), ',')();
    success           *= values.size() == 2 && std::abs(values[1] + 4.0) < 1.0e-12;

    for (double power : {0.8, 0.0, -0.2})
    {
      system.y().getData()[pmech->getVariableIndex()] = power;
      system.evaluateResidual();
      success *= std::abs(bus->q() - (6.0 - 2.0 - 5.0 * power)) < 1.0e-12;
      success *= std::abs(fixed->q() + 5.0 * power) < 1.0e-12;
    }

    system.setSystemBase(60.0, 50.0e6);
    system.y().getData()[pmech->getVariableIndex()] = 0.8;
    system.evaluateResidual();
    success *= std::abs(bus->q() - (6.0 - 1.0 - 2.0)) < 1.0e-12;

    return success.report(__func__);
  }

  TestOutcome pressureFeedback()
  {
    using State = Governor::Ggov1InternalVariables;
    SystemModelData<double, size_t> data;
    parseSystemContents(json::parse(R"({
      "buses": [
        {"number": 1, "name": "Grid", "class": "BusInfinite", "params": {}},
        {"number": 2, "name": "Terminal", "class": "GasBus"},
        {"number": 3, "name": "Supply", "class": "GasBusInfinite"}
      ],
      "signals": [{"signal_id": 1, "name": "Shaft power"}, {"signal_id": 2, "name": "Pressure"},
                  {"signal_id": 3, "name": "Fuel"}, {"signal_id": 4, "name": "Supply pressure"}],
      "devices": [
        {"class": "GenClassical", "id": "G", "ports": {"bus": 1, "pmech": 1}, "params": {"mva": 125}},
        {"class": "Ggov1", "id": "T", "ports": {"pmech": 1, "pgas": 2, "qfuel": 3},
         "params": {"Trate": 200, "Rselect": 0, "Kturb": 2, "Wfnl": 0.1, "Tb": 0.5, "Preg": 5e6, "Qbase": 10}},
        {"class": "GasLoad", "id": "L", "ports": {"bus": 2, "pgas": 2, "qfuel": 3}, "params": {}},
        {"class": "GasLoad", "id": "F", "ports": {"bus": 3, "pgas": 4, "qfuel": 3}, "params": {}}
      ]
    })"),
                        data);
    applyState(json::parse(R"({
      "buses": {"1": {"Vr": 1, "Vi": 0}, "2": {"p": 4e6, "q": 3}, "3": {"p": 6e6}},
      "devices": {"G": {"ir": 0.8, "ii": 0}}
    })"),
               data);
    SystemModel<double, size_t> system(data);
    system.allocate();
    TestStatus success = system.initialize() == 0;
    system.evaluateResidual();

    auto*      bus       = system.getGasBus(2);
    auto*      governor  = system.getComponent("Ggov1_T");
    auto*      load      = system.getComponent("GasLoad_L");
    const auto pressure  = system.getSignalNode(2)->getVariableIndex();
    const auto fuel      = system.getSignalNode(3)->getVariableIndex();
    auto*      y         = system.y().getData();
    success             *= std::abs(y[fuel] - 3.0) < 1e-12 && y[pressure] == 4e6;
    success             *= system.getSignalNode(4)->read() == 6e6;
    success             *= std::abs(bus->q()) < 1e-12 && std::abs(system.getGasBus(3)->q() + 3.0) < 1e-12;
    success             *= std::abs(governor->y().getData()[static_cast<size_t>(State::XACT)] - 0.375) < 1e-12;

    // Halve absolute pressure at fixed valve stroke and turbine lag state.
    y[bus->getVariableIndex(0)] = -2.0;
    system.evaluateResidual();
    success     *= std::abs(load->getResidual().getData()[0] + 2.0) < 1e-12;
    y[pressure]  = 2e6;
    y[fuel]      = 1.5;
    system.evaluateResidual();
    const auto* f  = governor->getResidual().getData();
    success       *= std::abs(f[static_cast<size_t>(State::QFUEL)]) < 1e-12;
    success       *= std::abs(f[static_cast<size_t>(State::XTURB)] + 0.3) < 1e-12;
    success       *= std::abs(f[static_cast<size_t>(State::XTEMP)] + 0.15) < 1e-12;
    success       *= std::abs(f[static_cast<size_t>(State::PMECH)]) < 1e-12;
    success       *= std::abs(bus->q() - 1.5) < 1e-12 && load->getResidual().getData()[0] == 0;

#ifdef GRIDKIT_ENABLE_ENZYME
    // At the regulator setpoint the smooth minimum has half the low-pressure slope.
    y[pressure] = 5e6;
    system.evaluateResidual();
    SystemModel<DependencyTracking::Variable, size_t> tracking(data);
    tracking.allocate();
    tracking.initialize();
    for (size_t i = 0; i < system.size(); ++i)
    {
      tracking.y().getData()[i].setValue(y[i]);
    }
    tracking.evaluateResidual();
    tracking.evaluateJacobian();
    const auto tracked = MapFromCsr(tracking.getCsrJacobian());
    system.evaluateJacobian();
    const auto jac        = MapFromCsr(system.getCsrJacobian());
    const auto derivative = [&](size_t row, size_t col, double step, double expected)
    {
      const double initial = y[col];
      y[col]               = initial + step;
      system.evaluateResidual();
      const double plus = system.getResidual().getData()[row];
      y[col]            = initial - step;
      system.evaluateResidual();
      const double diff = (plus - system.getResidual().getData()[row]) / (2 * step);
      y[col]            = initial;
      return std::abs(jac[row].at(col) - expected) < 1e-14 && std::abs(tracked[row].at(col) - expected) < 1e-14 && std::abs(diff - expected) < 1e-9;
    };
    success *= derivative(bus->getResidualIndex(0), fuel, 1e-5, -1.0);
    success *= derivative(load->getResidualIndex(0), pressure, 1.0, -1e-6);
    success *= derivative(load->getResidualIndex(0), bus->getVariableIndex(0), 1e-4, 1.0);
    success *= derivative(governor->getResidualIndex(static_cast<size_t>(State::QFUEL)), pressure, 1.0, 0.375 * 10 / (2 * 5e6));
    success *= system.getComponent("GasLoad_F")->nnz() == 1;
#endif
    y[system.getSignalNode(1)->getVariableIndex()]  = 0.0;
    success                                        *= governor->initialize() == 0;
    success                                        *= std::abs(y[fuel] - 1.0) < 1e-12;
    return success.report(__func__);
  }

#ifdef GRIDKIT_ENABLE_ENZYME
  TestOutcome coupledJacobian()
  {
    const auto                                        data = coupledCase();
    SystemModel<double, size_t>                       system(data);
    SystemModel<DependencyTracking::Variable, size_t> tracking(data);
    system.allocate();
    system.initialize();
    tracking.allocate();
    tracking.initialize();
    tracking.evaluateResidual();
    tracking.evaluateJacobian();

    auto*        bus     = system.getGasBus(2);
    const size_t row     = bus->getResidualIndex(0);
    const size_t col     = system.getSignalNode(1)->getVariableIndex();
    double&      pmech   = system.y().getData()[col];
    const auto   tracked = MapFromCsr(tracking.getCsrJacobian());
    TestStatus   success = true;
    for (double power : {0.8, 0.0})
    {
      pmech = power;
      system.evaluateResidual();
      system.evaluateJacobian();
      const auto jac  = MapFromCsr(system.getCsrJacobian());
      success        *= jac[row].size() == 1 && tracked[row].size() == 1;
      success        *= std::abs(jac[row].at(col) + 5.0) < 1.0e-12;
      success        *= std::abs(jac[row].at(col) - tracked[row].at(col)) < 1.0e-12;

      constexpr double step = 1.0e-6;
      pmech                 = power + step;
      system.evaluateResidual();
      const double plus = bus->q();
      pmech             = power - step;
      system.evaluateResidual();
      const double difference  = (plus - bus->q()) / (2 * step);
      success                 *= std::abs(jac[row].at(col) - difference) < 1.0e-8;
    }
    success *= system.getComponent("GasLoad_C")->nnz() == 0;
    success *= system.getComponent("GasLoad_F")->nnz() == 0;
    return success.report(__func__);
  }
#endif
} // namespace

int main()
{
  GridKit::Testing::TestingResults results;
  results += configuration();
  results += coupledResidual();
  results += pressureFeedback();
#ifdef GRIDKIT_ENABLE_ENZYME
  results += coupledJacobian();
#endif
  return results.summary();
}
