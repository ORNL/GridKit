#pragma once

#include <cmath>
#include <initializer_list>
#include <numbers>
#include <sstream>

#include <GridKit/Definitions.hpp>
#include <GridKit/Model/Gas/Pipe/Pipe.hpp>
#include <GridKit/Model/Gas/Reservoir/Reservoir.hpp>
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
