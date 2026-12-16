#pragma once

#include <algorithm>
#include <cmath>
#include <initializer_list>
#include <numbers>
#include <sstream>

#include <GridKit/Definitions.hpp>
#include <GridKit/Model/Gas/Compressor/Compressor.hpp>
#include <GridKit/Model/Gas/Injection/Injection.hpp>
#include <GridKit/Model/Gas/Junction/Junction.hpp>
#include <GridKit/Model/Gas/Pipe/Pipe.hpp>
#include <GridKit/Model/Gas/Reservoir/Reservoir.hpp>
#include <GridKit/Model/Gas/TradingHub/TradingHub.hpp>
#include <GridKit/Model/VariableMonitorController.hpp>
#include <GridKit/Testing/TestHelpers.hpp>
#include <GridKit/Testing/Testing.hpp>
#include <GridKit/Utilities/MapFromCsr.hpp>

namespace GridKit::Testing
{
  class GasTests
  {
  public:
    TestOutcome reservoir()
    {
      using namespace Gas;
      TestStatus success = true;

      ReservoirData<double, size_t> data;
      success                                        *= throws<std::invalid_argument>([&]()
                                               { Reservoir<double, size_t> source(data); });
      data.initial_values[ReservoirInitialValues::p]  = 0.0;
      success                                        *= !Reservoir<double, size_t>(data).verify().passed();

      data.initial_values[ReservoirInitialValues::p] = 4.0;
      Reservoir<double, size_t>                  source(data);
      PhasorDynamics::SignalNode<double, size_t> p;
      source.getPorts().out[ReservoirSignalOutputs::p].connect(&p);
      source.allocate();
      source.initialize();
      success *= source.verify().passed();
      success *= source.size() == 0;
      success *= p.getVariableIndex() == INVALID_INDEX<size_t>;
      success *= p.read() == 4.0;
      success *= source.pressureRate() == 0.0;
      return success.report(__func__);
    }

    TestOutcome junction()
    {
      using namespace Gas;
      TestStatus success = true;

      JunctionData<double, size_t> data;
      data.initial_values[JunctionInitialValues::p] = 2.0;
      Junction<double, size_t>                   tee(data);
      PhasorDynamics::SignalNode<double, size_t> p;
      tee.getPorts().out[JunctionSignalOutputs::p].connect(&p);
      tee.allocate();
      success *= &p.read() == &tee.y().getData()[0];

      ReservoirData<double, size_t> boundary;
      boundary.initial_values[ReservoirInitialValues::p] = 2.0;
      Reservoir<double, size_t> source(boundary);
      auto                      pipe_data = pipeData();
      pipe_data.monitored_variables       = {PipeMonitorableVariables::mout2};
      Pipe<double, size_t> inlet(1.0, 1.0, pipe_data);
      pipe_data.monitored_variables = {PipeMonitorableVariables::mout1};
      Pipe<double, size_t> outlet1(1.0, 1.0, pipe_data), outlet2(1.0, 1.0, pipe_data);
      inlet.connect(PipeNodes::node1, source);
      inlet.connect(PipeNodes::node2, tee);
      inlet.allocate();
      success *= !tee.verify().passed();
      for (auto* pipe : {&outlet1, &outlet2})
      {
        pipe->connect(PipeNodes::node1, tee);
        pipe->connect(PipeNodes::node2, source);
        pipe->allocate();
      }
      inlet.allocate();
      success *= tee.verify().passed();
      tee.initialize();

      // Each half segment contributes pi seconds of storage at p = 2.
      inlet.y().getData()[0]   = 5.0;
      outlet1.y().getData()[0] = 1.0;
      outlet2.y().getData()[0] = -2.0;
      tee.yp().getData()[0]    = tee.pressureRate();
      tee.evaluateResidual();
      success          *= isEqual(tee.yp().getData()[0], 2.0 / std::numbers::pi);
      success          *= isEqual(tee.getResidual().getData()[0], 0.0);
      const auto flows  = monitoredValues({inlet.getMonitor(), outlet1.getMonitor(), outlet2.getMonitor()});
      success          *= flows.size() == 4 && isEqual(flows[1], 3.0) && isEqual(flows[1] + flows[2] + flows[3], 0.0);
#ifdef GRIDKIT_ENABLE_ENZYME
      tee.updateTime(0.0, 1.0);
      tee.evaluateJacobian();
      auto* jac  = tee.getCooJacobian();
      success   *= jac->getNnz() == 4;
      success   *= isEqual(jac->getValues()[0], -1.5 - 3.0 * std::numbers::pi);
#endif
      success *= throws<std::logic_error>([&]()
                                          { inlet.connect(PipeNodes::node1, tee); });
      success *= tee.verify().passed();
      success *= isEqual(tee.pressureRate(), 2.0 / std::numbers::pi);
      return success.report(__func__);
    }

    TestOutcome regulatedDelivery()
    {
      using namespace Gas;
      using namespace PhasorDynamics;

      TestStatus                     success = true;
      TradingHubData<double, size_t> data;
      data.initial_values[TradingHubInitialValues::p] = 4.0;
      TradingHub<double, size_t>    hub(data);
      InjectionData<double, size_t> delivery;
      delivery.parameters[InjectionParameters::Preg] = 4.0;
      Injection<double, size_t>  injection(hub, delivery);
      SignalNode<double, size_t> request;
      double                     flow  = -2.0;
      size_t                     index = 2;
      request.link(&flow, &index);
      injection.getPorts().in[InjectionSignalInputs::m_inj].connect(&request);
      hub.allocate();
      hub.setVariableIndex(0, 1);
      injection.allocate();
      hub.initialize();
      injection.initialize();
      success *= injection.y().getData()[0] == flow;

      for (double p : {4.2, 4.0, 3.8})
      {
        hub.y().getData()[0] = p;
        injection.evaluateResidual();
        const double fraction  = std::min(1.0, p / 4.0);
        success               *= isEqual(injection.getResidual().getData()[0], (fraction - 1.0) * flow);
#ifdef GRIDKIT_ENABLE_ENZYME
        injection.evaluateJacobian();
        auto* jac  = injection.getCooJacobian();
        success   *= jac->getNnz() == 3;
        if (jac->getNnz() == 3)
        {
          success *= isEqual(jac->getValues()[1], p < 4.0 ? flow / 4.0 : 0.0);
          success *= isEqual(jac->getValues()[2], fraction);
        }
#endif
      }
      return success.report(__func__);
    }

    TestOutcome compressorAndPipe()
    {
      using namespace Gas;

      TestStatus success = true;
      using M            = PipeMonitorableVariables;

      TradingHubData<double, size_t> hub_data;
      hub_data.initial_values[TradingHubInitialValues::p] = 4.0;
      TradingHub<double, size_t> hub(hub_data);

      ReservoirData<double, size_t> reservoir_data;
      reservoir_data.initial_values[ReservoirInitialValues::p] = 2.0;
      Reservoir<double, size_t> reservoir(reservoir_data);

      CompressorData<double, size_t> compressor_data;
      compressor_data.initial_values[CompressorInitialValues::alpha] = 0.5;
      Compressor<double, size_t> compressor(hub, compressor_data);
      success *= !compressor.verify().passed();

      auto data                = pipeData();
      data.monitored_variables = {M::mout1, M::mout2, M::linepack};
      Pipe<double, size_t> pipe(1.0, 1.0, data);
      pipe.connect(PipeNodes::node1, compressor);
      pipe.connect(PipeNodes::node2, reservoir);

      hub.allocate();
      reservoir.allocate();
      compressor.allocate();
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

      const auto values  = monitoredValues({pipe.getMonitor()});
      success           *= values.size() == 4 && isEqual(values[1], 0.0) && isEqual(values[2], -2.0)
                 && isEqual(values[3], 3.0 * std::numbers::pi);

      Pipe<double, size_t> extra(1.0, 1.0, data);
      extra.connect(PipeNodes::node1, compressor);
      extra.connect(PipeNodes::node2, reservoir);
      success *= !compressor.verify().passed();
      return success.report(__func__);
    }

    TestOutcome pipe()
    {
      using namespace Gas;
      using M                  = PipeMonitorableVariables;
      TestStatus success       = true;
      auto       data          = pipeData();
      data.monitored_variables = {M::mout1, M::mout2, M::linepack};
      Pipe<double, size_t> pipe(1.0, 1.0, data);
      success *= !pipe.verify().passed();
      ReservoirData<double, size_t> boundary;
      boundary.initial_values[ReservoirInitialValues::p] = 2.0;
      Reservoir<double, size_t> left(boundary), right(boundary);
      pipe.connect(PipeNodes::node1, left);
      pipe.connect(PipeNodes::node2, right);
      pipe.allocate();
      success *= pipe.verify().passed();
      success *= pipe.size() == 1;
      pipe.initialize();
      success               *= isEqual(pipe.y().getData()[0], 0.0);
      pipe.y().getData()[0]  = -2.0;

      const auto values  = monitoredValues({pipe.getMonitor()});
      success           *= values.size() == 4 && isEqual(values[1], 2.0) && isEqual(values[2], -2.0)
                 && isEqual(values[3], 3.0 * std::numbers::pi);

      success *= throws<std::invalid_argument>([&]()
                                               { Pipe<double, size_t> invalid(0.0, 1.0, data); });
      success *= throws<std::invalid_argument>([&]()
                                               { Pipe<double, size_t> invalid(1.0, 0.0, data); });

      success                             *= throws<std::invalid_argument>([&]()
                                               { Pipe<double, size_t> invalid(1.0, 1.0, {}); });
      data.parameters[PipeParameters::b2]  = -1.0;
      success                             *= throws<std::invalid_argument>([&]()
                                               { Pipe<double, size_t> invalid(1.0, 1.0, data); });
      return success.report(__func__);
    }

    TestOutcome pipeInitialization()
    {
      using namespace Gas;
      TestStatus success                     = true;
      auto       data                        = pipeData();
      data.parameters[PipeParameters::dxmax] = 0.5;
      data.monitored_variables               = {PipeMonitorableVariables::mout1, PipeMonitorableVariables::mout2};

      for (bool reverse : {false, true})
      {
        ReservoirData<double, size_t> boundary;
        boundary.monitored_variables                       = {ReservoirMonitorableVariables::m};
        boundary.initial_values[ReservoirInitialValues::p] = reverse ? 1.0 : 2.0;
        Reservoir<double, size_t> left(boundary);
        boundary.initial_values[ReservoirInitialValues::p] = reverse ? 2.0 : 1.0;
        Reservoir<double, size_t> right(boundary);
        Pipe<double, size_t>      pipe(1.0, 1.0, data);
        pipe.connect(PipeNodes::node1, left);
        pipe.connect(PipeNodes::node2, right);
        pipe.allocate();
        pipe.initialize();
        pipe.evaluateResidual();
        success *= pipe.size() == 3;
        for (size_t i = 0; i < pipe.size(); ++i)
        {
          success *= isEqual(pipe.getResidual().getData()[i], 0.0, 1e-12);
        }

        // The pressure potential difference is Pi(2) - Pi(1) = 25/12.
        const double m      = (reverse ? -1.0 : 1.0) * 20.0 * std::numbers::pi * std::sqrt(25.0 / 12.0);
        const auto   flows  = monitoredValues({pipe.getMonitor(), left.getMonitor(), right.getMonitor()});
        success            *= flows.size() == 5 && isEqual(flows[1], -m, 1e-12) && isEqual(flows[2], m, 1e-12)
                   && isEqual(flows[3], -flows[1]) && isEqual(flows[4], -flows[2]);
      }
      return success.report(__func__);
    }

#ifdef GRIDKIT_ENABLE_ENZYME
    TestOutcome pipeJacobian()
    {
      TestStatus success = true;
      for (double m : {0.0, -2.0, 2.0})
      {
        const auto enzyme   = pipeJacobian<double>(m);
        const auto tracked  = pipeJacobian<DependencyTracking::Variable>(m);
        success            *= enzyme.size() == tracked.size();
        for (size_t i = 0; i < tracked.size(); ++i)
        {
          success *= isEqual(enzyme.at(i), tracked[i], 1e-12);
        }
      }
      return success.report(__func__);
    }
#endif

  private:
    static std::vector<double> monitoredValues(std::initializer_list<const Model::VariableMonitorBase*> monitors)
    {
      double                                   time = 0.0;
      Model::VariableMonitorController<double> monitor(time);
      std::stringstream                        output;
      for (auto* entry : monitors)
      {
        monitor.addMonitor(entry);
      }
      monitor.addSink({Model::VariableMonitorFormat::CSV}, output);
      monitor.print();
      return Tokenizer<double>(output.str(), ',')();
    }

#ifdef GRIDKIT_ENABLE_ENZYME
    template <typename ScalarT>
    static std::vector<DependencyTracking::Variable::DependencyMap> pipeJacobian(double m)
    {
      using namespace Gas;
      ReservoirData<double, size_t> boundary;
      boundary.initial_values[ReservoirInitialValues::p] = 2.0;
      Reservoir<ScalarT, size_t> left(boundary), right(boundary);
      auto                       data        = pipeData();
      data.parameters[PipeParameters::dxmax] = 0.5;
      Pipe<ScalarT, size_t> pipe(1.0, 1.0, data);
      pipe.connect(PipeNodes::node1, left);
      pipe.connect(PipeNodes::node2, right);
      pipe.allocate();
      pipe.initialize();
      pipe.y().getData()[1] += m;
      pipe.y().getData()[2] += m / 2;
      pipe.updateTime(0.0, 0.37);
      pipe.evaluateResidual();
      pipe.evaluateJacobian();
      if constexpr (std::is_same_v<ScalarT, double>)
      {
        pipe.constructCsr();
      }
      return MapFromCsr(pipe.getCsrJacobian());
    }
#endif

    static Gas::PipeData<double, size_t> pipeData()
    {
      using P = Gas::PipeParameters;
      Gas::PipeData<double, size_t> data;
      data.parameters = {{P::L, 1.0}, {P::D, 2.0}, {P::lambda, 0.01}, {P::a, 1.0}, {P::b2, 0.25}};
      return data;
    }
  };
} // namespace GridKit::Testing
