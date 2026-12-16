#pragma once

#include <cmath>
#include <cstddef>
#include <initializer_list>
#include <numbers>
#include <sstream>
#include <stdexcept>
#include <type_traits>
#include <vector>

#include <GridKit/Definitions.hpp>
#include <GridKit/LinearAlgebra/Vector/Vector.hpp>
#include <GridKit/Model/Gas/Pipe/Pipe.hpp>
#include <GridKit/Model/Gas/Reservoir/Reservoir.hpp>
#include <GridKit/Model/Signals/SignalConnector/SignalConnector.hpp>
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
      using ReservoirT   = Reservoir<double, size_t>;
      TestStatus success = true;

      ReservoirData<double, size_t> data;
      success *= throws<std::invalid_argument>([&]()
                                               { ReservoirT source(data); });

      data.initial_values[ReservoirInitialValues::p] = 0.0;

      success *= !ReservoirT(data).verify().passed();

      data.initial_values[ReservoirInitialValues::p] = 4.0;
      ReservoirT                               source(data);
      Signals::SignalConnector<double, size_t> p;
      source.getPorts().out[ReservoirSignalOutputs::p].connect(&p);
      success *= source.allocate() == 0;
      success *= source.initialize() == 0;
      success *= p.linked();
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
      using PipeT              = Pipe<double, size_t>;
      using MonitorT           = PipeMonitorableVariables;
      TestStatus success       = true;
      auto       data          = pipeData();
      data.monitored_variables = {MonitorT::mout1,
                                  MonitorT::mout2,
                                  MonitorT::linepack};
      PipeT pipe(1.0, 1.0, data);
      success *= !pipe.verify().passed();
      ReservoirData<double, size_t> boundary;
      boundary.initial_values[ReservoirInitialValues::p] = 2.0;
      Reservoir<double, size_t> left(boundary), right(boundary);
      pipe.connect(PipeNodes::node1, left);
      success *= !pipe.verify().passed();
      success *= throws<std::logic_error>([&]()
                                          { pipe.connect(PipeNodes::node1, right); });
      pipe.connect(PipeNodes::node2, right);
      success *= pipe.allocate() == 0;
      success *= pipe.verify().passed();
      success *= pipe.size() == 1;
      success *= pipe.initialize() == 0;
      success *= isEqual(pipe.y().getData()[0], 0.0);

      pipe.y().getData()[0] = -2.0;
      pipe.y().setDataUpdated();

      const auto values = monitoredValues({pipe.getMonitor()});

      success *= values.size() == 4 && isEqual(values[1], 2.0)
                 && isEqual(values[2], -2.0)
                 && isEqual(values[3], 3.0 * std::numbers::pi);

      success *= throws<std::invalid_argument>([&]()
                                               { PipeT invalid(0.0, 1.0, data); });
      success *= throws<std::invalid_argument>([&]()
                                               { PipeT invalid(1.0, 0.0, data); });
      success *= throws<std::invalid_argument>([&]()
                                               { PipeT invalid(1.0, 1.0, {}); });

      data.parameters[PipeParameters::b2]  = -1.0;
      success                             *= throws<std::invalid_argument>([&]()
                                               { PipeT invalid(1.0, 1.0, data); });
      return success.report(__func__);
    }

    TestOutcome pipeInitialization()
    {
      using namespace Gas;
      TestStatus success                     = true;
      auto       data                        = pipeData();
      data.parameters[PipeParameters::dxmax] = 0.5;
      data.monitored_variables               = {PipeMonitorableVariables::mout1,
                                                PipeMonitorableVariables::mout2};

      for (bool reverse : {false, true})
      {
        ReservoirData<double, size_t> boundary;
        boundary.monitored_variables = {ReservoirMonitorableVariables::m};

        boundary.initial_values[ReservoirInitialValues::p] = reverse ? 1.0 : 2.0;
        Reservoir<double, size_t> left(boundary);
        boundary.initial_values[ReservoirInitialValues::p] = reverse ? 2.0 : 1.0;
        Reservoir<double, size_t> right(boundary);
        Pipe<double, size_t>      pipe(1.0, 1.0, data);
        pipe.connect(PipeNodes::node2, right);
        pipe.connect(PipeNodes::node1, left);
        success *= pipe.allocate() == 0;
        success *= pipe.initialize() == 0;
        success *= pipe.evaluateResidual() == 0;
        success *= pipe.size() == 3;
        for (size_t i = 0; i < pipe.size(); ++i)
        {
          success *= isEqual(pipe.getResidual().getData()[i], 0.0, 1e-12);
        }

        /// The pressure potential difference is Pi(2) - Pi(1) = 25/12.
        const double m = (reverse ? -20.0 : 20.0) * std::numbers::pi
                         * std::sqrt(25.0 / 12.0);
        const auto flows = monitoredValues({pipe.getMonitor(),
                                            left.getMonitor(),
                                            right.getMonitor()});

        success *= flows.size() == 5 && isEqual(flows[1], -m, 1e-12)
                   && isEqual(flows[2], m, 1e-12)
                   && isEqual(flows[3], -flows[1])
                   && isEqual(flows[4], -flows[2]);
      }
      return success.report(__func__);
    }

    TestOutcome pipeDefaultDensity()
    {
      using namespace Gas;
      TestStatus success = true;
      auto       data    = pipeData();
      data.parameters.erase(PipeParameters::b2);
      data.parameters[PipeParameters::dxmax] = 0.5;
      ReservoirData<double, size_t> boundary;
      boundary.initial_values[ReservoirInitialValues::p] = 1.0;
      Reservoir<double, size_t> left(boundary);
      boundary.initial_values[ReservoirInitialValues::p] = 2.0;
      Reservoir<double, size_t> right(boundary);
      Pipe<double, size_t>      pipe(2.0, 4.0, data);
      pipe.connect(PipeNodes::node1, left);
      pipe.connect(PipeNodes::node2, right);
      success *= pipe.allocate() == 0;
      success *= pipe.initialize() == 0;

      /// With b2 = 0, squared pressure is linear along the pipe.
      const double m  = -10.0 * std::numbers::pi * std::sqrt(1.5);
      const auto*  y  = pipe.y().getData();
      success        *= isEqual(y[0], std::sqrt(2.5));
      success        *= isEqual(y[1], m) && isEqual(y[2], m);
      success        *= pipe.evaluateResidual() == 0;
      for (size_t i = 0; i < pipe.size(); ++i)
      {
        success *= isEqual(pipe.getResidual().getData()[i], 0.0, 1e-12);
      }
      return success.report(__func__);
    }

    TestOutcome pipeTerminal()
    {
      using namespace Gas;
      TestStatus                              success = true;
      LinearAlgebra::Vector<double, long int> y, yp, f, abs_tol;
      for (auto* vector : {&y, &yp, &f, &abs_tol})
      {
        vector->resize(8);
      }

      ReservoirData<double, long int> boundary;
      boundary.initial_values[ReservoirInitialValues::p] = 2.0;
      Reservoir<double, long int> left(boundary);
      PressureNode                right;
      auto                        data = pipeData<long int>();
      data.monitored_variables         = {PipeMonitorableVariables::mout2};
      Pipe<double, long int> pipe(2.0, 4.0, data);
      pipe.connect(PipeNodes::node1, left);
      pipe.connect(PipeNodes::node2, right);
      success *= pipe.bind(y, yp, f, abs_tol, 1) == 0;
      success *= pipe.allocate() == 0;
      success *= pipe.initialize() == 0;
      success *= y.getData()[1] > 0.0;

      /// Reinitialize at equal pressures after moving the pipe's state vector.
      right.p  = 2.0;
      success *= pipe.bind(y, yp, f, abs_tol, 2) == 0;
      success *= pipe.allocate() == 0;
      pipe.setVariableIndex(0, 2);
      pipe.setResidualIndex(0, 4);
      success *= pipe.initialize() == 0;
      success *= y.getData()[2] == 0.0;
      success *= right.flows_.size() == 1 && right.flows_[0].variableIndex() == 2;

      const double storage  = 0.75 * std::numbers::pi;
      success              *= isEqual(right.storage_.value(right.p), storage);

#ifdef GRIDKIT_ENABLE_ENZYME
      /// At zero flow the terminal pressure derivative is -1/Tm.
      pipe.updateTime(0.0, 0.37);
      success         *= pipe.evaluateJacobian() == 0;
      auto*  jacobian  = pipe.getCooJacobian();
      double dp        = 0.0;
      for (long int i = 0; i < pipe.nnz(); ++i)
      {
        success           *= jacobian->getRowData()[i] == 4;
        const auto column  = jacobian->getColData()[i];
        success           *= column == 2 || column == right.pressureIndex();
        if (column == right.pressureIndex())
        {
          dp += jacobian->getValues()[i];
        }
      }
      success *= isEqual(dp, -std::numbers::pi / 2);
#endif

      y.getData()[2] = 3.0;
      y.setDataUpdated();
      yp.getData()[2] = 1.0;
      yp.setDataUpdated();
      success *= isEqual(right.netFlow(), 3.0);
      success *= pipe.evaluateResidual() == 0;
      success *= isEqual(f.getData()[2], -1.0 - 0.005 * 9 / (4 * std::numbers::pi));

      const auto   values   = monitoredValues({pipe.getMonitor()});
      const double outflow  = 3.0 - storage * right.pressureRate();
      success              *= values.size() == 2 && isEqual(values[1], outflow);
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
    /// A variable-pressure terminal with its own column in the system Jacobian.
    struct PressureNode final : Gas::Node<double, long int>
    {
      using Node::flows_;
      using Node::netFlow;
      using Node::storage_;
      double p{1.0};

      double initialPressure() const override
      {
        return p;
      }

      double pressure() const override
      {
        return p;
      }

      double pressureRate() const override
      {
        return 0.5;
      }

      long int pressureIndex() const override
      {
        return 7;
      }

      Model::ConfigurationChecks verify() const override
      {
        return {};
      }

      int allocate() override
      {
        return 0;
      }

      int initialize() override
      {
        return 0;
      }

      int tagDifferentiable() override
      {
        return 0;
      }

      int setAbsoluteTolerance(double) override
      {
        return 0;
      }

      int evaluateResidual() override
      {
        return 0;
      }

      int evaluateJacobian() override
      {
        return 0;
      }
    };

    static std::vector<double> monitoredValues(
        std::initializer_list<const Model::VariableMonitorBase*> monitors)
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
    template <typename scalar_type>
    static auto pipeJacobian(double m)
        -> std::vector<DependencyTracking::Variable::DependencyMap>
    {
      using namespace Gas;
      using ScalarT = scalar_type;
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
      pipe.y().setDataUpdated();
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

    template <typename index_type = size_t>
    static Gas::PipeData<double, index_type> pipeData()
    {
      using ParamT = Gas::PipeParameters;
      Gas::PipeData<double, index_type> data;
      data.parameters = {{ParamT::L, 1.0},
                         {ParamT::D, 2.0},
                         {ParamT::lambda, 0.01},
                         {ParamT::a, 1.0},
                         {ParamT::b2, 0.25}};
      return data;
    }
  };
} // namespace GridKit::Testing
