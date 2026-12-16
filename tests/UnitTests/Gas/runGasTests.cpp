#include <numbers>
#include <sstream>

#include <GridKit/Definitions.hpp>
#include <GridKit/Model/Gas/Compressor/Compressor.hpp>
#include <GridKit/Model/Gas/Injection/Injection.hpp>
#include <GridKit/Model/Gas/Junction/Junction.hpp>
#include <GridKit/Model/Gas/Pipe/Pipe.hpp>
#include <GridKit/Model/Gas/Reservoir/Reservoir.hpp>
#include <GridKit/Model/Gas/TradingHub/TradingHub.hpp>
#include <GridKit/Model/PhasorDynamics/SignalSource/ConstantSignalSource.hpp>
#include <GridKit/Model/VariableMonitorController.hpp>
#include <GridKit/Testing/TestHelpers.hpp>
#include <GridKit/Testing/Testing.hpp>

namespace
{
  using namespace GridKit;
  using namespace GridKit::Gas;
  using namespace GridKit::PhasorDynamics;
  using namespace GridKit::Testing;

  TestOutcome reservoirAndInjection()
  {
    TestStatus success = true;

    ReservoirData<double, size_t> data;
    data.initial_values[ReservoirInitialValues::p] = 4.0;
    Reservoir<double, size_t> reservoir(data);

    InjectionData<double, size_t> delivery;
    delivery.parameters[InjectionParameters::Preg] = 8.0;
    Injection<double, size_t> injection(delivery);

    ConstantSignalSource<double, size_t> source({});
    SignalNode<double, size_t>           p, request, m;
    reservoir.getPorts().out[ReservoirSignalOutputs::p].connect(&p);
    source.getPorts().out[ConstantSignalSourceSignalOutputs::sr].connect(&request);
    injection.getNodePorts()[InjectionNodes::node].connect(&reservoir);
    injection.getPorts().in[InjectionSignalInputs::m_inj].connect(&request);
    injection.getPorts().out[InjectionSignalOutputs::m].connect(&m);

    reservoir.allocate();
    source.allocate();
    injection.allocate();
    reservoir.initialize();
    success *= reservoir.size() == 0;
    success *= p.getVariableIndex() == INVALID_INDEX<size_t>;
    success *= p.read() == 4.0;
    success *= reservoir.pressureRate() == 0.0;
    success *= injection.verify().passed();

    source.setReal(-2.0);
    injection.initialize();
    success *= isEqual(m.read(), -1.0);
    source.setReal(2.0);
    injection.evaluateResidual();
    success *= isEqual(injection.getResidual().getData()[0], 2.0);
#ifdef GRIDKIT_ENABLE_ENZYME
    injection.evaluateJacobian();
    success *= injection.getCooJacobian()->getNnz() == 1;
#endif
    return success.report(__func__);
  }

  TestOutcome junctionTerminals()
  {
    TestStatus success = true;

    JunctionData<double, size_t> data;
    data.initial_values[JunctionInitialValues::p] = 1.0;
    Junction<double, size_t>  tee(data);
    Injection<double, size_t> supply({}), load({}), third({});
    tee.connectTerminal(supply, 0, 1);
    tee.connectTerminal(load, 0, 1);
    tee.connectTerminal(third, 0, 1);
    success *= !tee.verify().passed();

    tee.clearTerminals();
    using P = PipeParameters;
    PipeData<double, size_t> pipe_data;
    pipe_data.parameters = {{P::L, 1.0}, {P::D, 2.0}, {P::lambda, 0.01}, {P::a, 1.0}};
    Pipe<double, size_t> pipe(1.0, 1.0, pipe_data);
    tee.connectTerminal(pipe, 0, -1, 1.0);
    tee.connectTerminal(supply, 0, 1);
    success *= !tee.verify().passed();
    tee.connectTerminal(load, 0, 1);
    success *= tee.verify().passed();
    tee.connectTerminal(third, 0, 1);
    success *= !tee.verify().passed();
    return success.report(__func__);
  }

  TestOutcome compressorAndPipe()
  {
    TestStatus success = true;
    using P            = PipeParameters;
    using M            = PipeMonitorableVariables;

    TradingHubData<double, size_t> hub_data;
    hub_data.initial_values[TradingHubInitialValues::p] = 4.0;
    TradingHub<double, size_t> hub(hub_data);

    ReservoirData<double, size_t> reservoir_data;
    reservoir_data.initial_values[ReservoirInitialValues::p] = 2.0;
    Reservoir<double, size_t> reservoir(reservoir_data);

    CompressorData<double, size_t> compressor_data;
    compressor_data.initial_values[CompressorInitialValues::alpha] = 0.5;
    Compressor<double, size_t> compressor(compressor_data);
    compressor.getNodePorts()[CompressorNodes::node].connect(&hub);

    PipeData<double, size_t> data;
    data.parameters          = {{P::L, 1.0}, {P::D, 2.0}, {P::lambda, 0.01}, {P::a, 1.0}, {P::b2, 0.25}};
    data.monitored_variables = {M::mout1, M::mout2, M::linepack};
    Pipe<double, size_t> pipe(1.0, 1.0, data);
    pipe.getNodePorts()[PipeNodes::node1].connect(&compressor);
    pipe.getNodePorts()[PipeNodes::node2].connect(&reservoir);

    hub.allocate();
    reservoir.allocate();
    compressor.allocate();
    success *= !compressor.verify().passed();
    pipe.allocate();
    success *= hub.verify().passed();
    success *= compressor.verify().passed();
    success *= pipe.size() == 1;
    hub.initialize();
    compressor.initialize();
    pipe.initialize();

    // Reverse flow fills the half segment at the compressor discharge.
    pipe.y().getData()[0] = -2.0;
    hub.initializePressureRate();
    hub.evaluateResidual();
    success *= isEqual(hub.getResidual().getData()[0], 0.0);
    success *= isEqual(hub.pressureRate(), 4.0 / std::numbers::pi);
    success *= isEqual(compressor.pressureRate(), 2.0 / std::numbers::pi);

    double                                   time = 0.0;
    Model::VariableMonitorController<double> monitor(time);
    std::stringstream                        output;
    monitor.addMonitor(pipe.getMonitor());
    monitor.addSink({Model::VariableMonitorFormat::CSV}, output);
    monitor.print();
    const auto values  = Tokenizer<double>(output.str(), ',')();
    success           *= values.size() == 4 && isEqual(values[1], 0.0) && isEqual(values[2], -2.0)
               && isEqual(values[3], 3.0 * std::numbers::pi);

    compressor.connectTerminal(pipe, 0, 1);
    success *= !compressor.verify().passed();
    return success.report(__func__);
  }
} // namespace

int main()
{
  GridKit::Testing::TestingResults result;
  result += reservoirAndInjection();
  result += junctionTerminals();
  result += compressorAndPipe();
  return result.summary();
}
