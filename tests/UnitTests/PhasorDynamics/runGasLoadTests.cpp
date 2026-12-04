/**
 * @file runGasLoadTests.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 */

#include <cmath>
#include <sstream>

#include <GridKit/Definitions.hpp>
#include <GridKit/Model/PhasorDynamics/Gas/GasBus/GasBus.hpp>
#include <GridKit/Model/PhasorDynamics/Gas/GasLoad/GasLoad.hpp>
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
#ifdef GRIDKIT_ENABLE_ENZYME
  results += coupledJacobian();
#endif
  return results.summary();
}
