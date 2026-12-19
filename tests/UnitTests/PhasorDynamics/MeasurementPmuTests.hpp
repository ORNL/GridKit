#pragma once

#include <cmath>
#include <numbers>
#include <type_traits>

#include <GridKit/Definitions.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/Bus.hpp>
#include <GridKit/Model/PhasorDynamics/Measurement/PMU/Pmu.hpp>
#include <GridKit/Testing/Testing.hpp>
#include <GridKit/Utilities/MapFromCsr.hpp>

namespace GridKit::Testing
{
  class MeasurementPmuTests
  {
    using Data                     = PhasorDynamics::Measurement::PmuData<double, size_t>;
    using Tracked                  = DependencyTracking::Variable;
    static constexpr double two_pi = 2 * std::numbers::pi;

    static Data makeData(double freq)
    {
      Data data;
      data.device_class                              = "Pmu";
      data.disambiguation_string                     = "meter";
      data.initial_values[Data::InitialValues::freq] = freq;
      return data;
    }

    template <typename T>
    struct Fixture
    {
      PhasorDynamics::Bus<T, size_t>              bus;
      PhasorDynamics::SignalNode<T, size_t>       freq;
      PhasorDynamics::Measurement::Pmu<T, size_t> pmu;

      explicit Fixture(const Data& data, double vr = 0.8, double vi = 0.6)
        : bus(T{vr}, T{vi}), pmu(data)
      {
        bus.allocate();
        bus.setVariableIndex(0, 2);
        bus.setVariableIndex(1, 3);
        bus.initialize();
        pmu.getBusPorts().template get<Data::Buses::bus>().connect(&bus);
        pmu.getPorts().out.template get<Data::SignalOutputs::freq>().connect(&freq);
        pmu.allocate();
      }
    };

  public:
    TestOutcome configuration()
    {
      TestStatus                                       success = true;
      auto                                             data    = makeData(1.0);
      PhasorDynamics::Measurement::Pmu<double, size_t> missing(data);
      success *= !missing.verify().passed();
      Fixture<double> zero(data, 0, 0);
      success *= zero.pmu.initialize() != 0;
      Fixture<double> inconsistent(makeData(60.0));
      success                              *= inconsistent.pmu.initialize() != 0;
      data.parameters[Data::Parameters::T]  = 0.0;
      Fixture<double> invalid(data);
      success *= !invalid.pmu.verify().passed();
      return success.report(__func__);
    }

    TestOutcome measurement()
    {
      TestStatus success = true;
      for (const double base : {50.0, 60.0})
      {
        auto         data = makeData(1.0);
        const double T    = base == 50.0 ? 0.1 : 0.05;
        if (base == 50.0)
          data.parameters[Data::Parameters::T] = T;
        Fixture<double> test(data);
        auto&           pmu = test.pmu;
        pmu.setSystemBase(base, 100e6);
        success *= pmu.initialize() == 0;
        pmu.tagDifferentiable();
        success *= pmu.tag()[0] && !pmu.tag()[1];
        success *= test.freq.getVariableIndex() == 1;
        success *= test.freq.read() == 1.0;
        pmu.evaluateResidual();
        const auto* f  = pmu.getResidual().getData();
        success       *= std::abs(f[0]) < 1e-12 && std::abs(f[1]) < 1e-12;

        // Track a rotating phasor across the angle wrap in either direction.
        for (const double df : {-0.25, 0.25})
        {
          const double rate     = two_pi * df;
          const double angle    = std::numbers::pi + 0.5 * rate * T;
          test.bus.Vr()         = 0.9 * std::cos(angle);
          test.bus.Vi()         = 0.9 * std::sin(angle);
          pmu.y().getData()[0]  = angle - rate * T;
          pmu.yp().getData()[0] = rate;
          pmu.y().getData()[1]  = 1.0;
          pmu.evaluateResidual();
          success              *= std::abs(f[0]) < 1e-12;
          success              *= std::abs(f[1] - df / base) < 1e-12;
          pmu.y().getData()[1]  = 1.0 + df / base;
          pmu.evaluateResidual();
          success *= std::abs(f[1]) < 1e-12;
          success *= test.freq.read() == 1.0 + df / base;
        }
        test.bus.Vr() = test.bus.Vi() = 0.0;
        pmu.yp().getData()[0]         = 0.0;
        pmu.y().getData()[1]          = 1.0;
        pmu.evaluateResidual();
        success *= f[0] == 0.0 && std::abs(f[1]) < 1e-12;
        success *= pmu.initialize() == 0;
        success *= std::abs(pmu.y().getData()[0] - std::atan2(0.6, 0.8)) < 1e-12;
      }
      return success.report(__func__);
    }

#ifdef GRIDKIT_ENABLE_ENZYME
    TestOutcome jacobian()
    {
      TestStatus       success = true;
      Fixture<double>  enzyme(makeData(1.0));
      Fixture<Tracked> tracked(makeData(1.0));
      success *= enzyme.pmu.initialize() == 0 && tracked.pmu.initialize() == 0;

      auto evaluate = []<typename T>(Fixture<T>& test, double magnitude)
      {
        test.bus.Vr() = 0.8 * magnitude;
        test.bus.Vi() = 0.6 * magnitude;
        if constexpr (std::is_same_v<T, Tracked>)
        {
          test.bus.Vr().setVariableNumber(4);
          test.bus.Vi().setVariableNumber(6);
        }
        test.pmu.updateTime(0.0, 3.0);
        test.pmu.evaluateResidual();
        test.pmu.evaluateJacobian();
      };

      for (double magnitude : {0.0, 1.0})
      {
        evaluate(enzyme, magnitude);
        evaluate(tracked, magnitude);
        const auto rows    = MapFromCsr(tracked.pmu.getCsrJacobian());
        auto*      matrix  = enzyme.pmu.getCooJacobian();
        success           *= matrix->getNnz() == 7;
        for (size_t i = 0; i < matrix->getNnz(); ++i)
        {
          const auto row  = matrix->getRowData()[i];
          const auto col  = matrix->getColData()[i];
          success        *= std::abs(matrix->getValues()[i] - rows[row].at(col)) < 1e-12;
        }
        success *= std::abs(rows[0].at(0) + 3.0 + 20.0 * magnitude) < 1e-12;
        success *= std::abs(rows[0].at(2) + 12.0 * magnitude) < 1e-12;
        success *= std::abs(rows[0].at(3) - 16.0 * magnitude) < 1e-12;
        success *= std::abs(rows[1].at(0) + 20.0 * magnitude / (two_pi * 60.0)) < 1e-12;
        success *= rows[1].at(1) == -1.0;
      }
      return success.report(__func__);
    }
#endif
  };
} // namespace GridKit::Testing
