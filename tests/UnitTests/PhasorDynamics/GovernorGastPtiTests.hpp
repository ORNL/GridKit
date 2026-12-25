#pragma once

#include <array>
#include <utility>
#include <vector>

#include <GridKit/Model/PhasorDynamics/Governor/GASTPTI/GastPti.hpp>
#include <GridKit/Testing/Testing.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

#include "ComponentTests.hpp"

namespace GridKit
{
  namespace Testing
  {
    template <typename scalar_type, typename index_type>
    class GovernorGastPtiTests
    {
    public:
      using ScalarT = scalar_type;
      using IdxT    = index_type;
      using RealT   = typename PhasorDynamics::Component<ScalarT, IdxT>::RealT;

      GovernorGastPtiTests()  = default;
      ~GovernorGastPtiTests() = default;

      /// The tests every component must pass.
      TestingResults component()
      {
        return ComponentTests<PhasorDynamics::Governor::GastPti,
                              PhasorDynamics::Governor::GastPtiData>(makeData())
            .all();
      }

      /// Each documented condition on the parameters and ports is enforced.
      TestOutcome validation()
      {
        TestStatus success = true;

        const std::array<std::pair<Params, RealT>, 9> invalid_parameters{{
            {Params::R, 0.0},
            {Params::T1, -1.0},
            {Params::T2, -1.0},
            {Params::T3, -1.0},
            {Params::At, -1.0},
            {Params::Kt, -1.0},
            {Params::Dturb, -1.0},
            {Params::Trate, 0.0},
            {Params::Vmin, 2.0}, // above Vmax
        }};
        for (const auto& [parameter, value] : invalid_parameters)
        {
          success *= Fixture::rejects(makeData(), parameter, value);
        }

        Fixture no_system_base(makeData());
        no_system_base.model().setSystemBase(60.0, 0.0);
        success *= !no_system_base.model().verify().passed();

        // The pmech output is required.
        PhasorDynamics::Governor::GastPti<ScalarT, IdxT> unconnected(makeData());
        success *= !unconnected.verify().passed();

        // A connected input needs a source, and that source cannot be pmech.
        auto pmech_index = static_cast<IdxT>(Internal::PMECH);
        for (const auto input : Utilities::enum_values<Inputs>())
        {
          PhasorDynamics::SignalNode<ScalarT, IdxT> signal;
          Fixture                                   governor(makeData(), {input});
          governor.model().getPorts().in[input].connect(&signal);
          success *= !governor.model().verify().passed();

          signal.link(&governor.y(Internal::PMECH), &pmech_index);
          success *= !governor.model().verify().passed();
        }

        // Speed and reference cannot share a signal.
        ScalarT                                   value = 0.0;
        IdxT                                      index = 10;
        PhasorDynamics::SignalNode<ScalarT, IdxT> signal;
        signal.link(&value, &index);
        Fixture governor(makeData(), {Inputs::speed, Inputs::pref});
        governor.model().getPorts().in[Inputs::speed].connect(&signal);
        governor.model().getPorts().in[Inputs::pref].connect(&signal);
        success *= !governor.model().verify().passed();

        return success.report(__func__);
      }

      /// Initialization finds the fuel flow and reference that deliver the
      /// given mechanical power, and rejects a start it cannot reproduce.
      TestOutcome operatingPoint()
      {
        TestStatus success = true;

        // The fuel flow covers the power and the damping: 2 * 0.15 + 2 * 0.1.
        Fixture governor(makeData());
        success *= governor.startsAtRest();
        success *= matches("XVALVE", governor.y(Internal::XVALVE), 0.5);
        success *= matches("XFLOW", governor.y(Internal::XFLOW), 0.5);
        success *= matches("XTEMP", governor.y(Internal::XTEMP), 0.5);
        success *= matches("VLOAD", governor.y(Internal::VLOAD), 0.5);
        success *= matches("VTEMP", governor.y(Internal::VTEMP), 0.65); // 0.6 + 0.5 * (0.6 - 0.5)
        success *= matches("VLV", governor.y(Internal::VLV), 0.5);
        success *= matches("PMECH", governor.y(Internal::PMECH), 0.15);
        success *= matches("speed", governor.signal(Inputs::speed), 0.1);
        success *= matches("pref", governor.signal(Inputs::pref), 0.35); // (0.5 + 0.1 / 0.5) / 2

        // Just below the temperature limit the selector is at its smoothest.
        auto near_limit                    = makeData();
        near_limit.parameters[Params::At]  = 0.505;
        success                           *= Fixture(near_limit).startsAtRest();

        // A fixed valve may start above the temperature limit.
        success *= Fixture(makeFixedValveData()).startsAtRest();

        // The warning and errors below are expected.
        const auto previous_verbosity = Utilities::Logger::verbosity();
        Utilities::Logger::setVerbosity(Utilities::Logger::Verbosity::NONE);

        // Zero time constants are raised to a floor.
        auto floored = makeData();
        for (const auto parameter : {Params::T1, Params::T2, Params::T3})
        {
          floored.parameters[parameter] = 0.0;
        }
        success *= Fixture(floored).startsAtRest();

        // A fuel flow of 0.5 lies outside each of these limits.
        const std::array<std::pair<Params, RealT>, 3> invalid_limits{{
            {Params::Vmax, 0.25},
            {Params::Vmin, 0.75},
            {Params::At, 0.25},
        }};
        for (const auto& [limit, value] : invalid_limits)
        {
          auto data               = makeData();
          data.parameters[limit]  = value;
          success                *= Fixture(data).initialize() != 0;
        }

        Utilities::Logger::setVerbosity(previous_verbosity);
        return success.report(__func__);
      }

      /// Every documented equation, evaluated by hand at one state.
      TestOutcome equations()
      {
        TestStatus success = true;

        Fixture governor(makeData());
        success *= governor.initialize() == 0;

        governor.signal(Inputs::speed) = 1.0;
        governor.signal(Inputs::pref)  = 1.0;

        governor.y(Internal::XVALVE) = 0.5;
        governor.y(Internal::XFLOW)  = 2.0;
        governor.y(Internal::XTEMP)  = 3.0;
        governor.y(Internal::VLOAD)  = 1.0;
        governor.y(Internal::VTEMP)  = 4.0;
        governor.y(Internal::VLV)    = 2.0;
        governor.y(Internal::PMECH)  = 1.5;

        governor.yp(Internal::XVALVE) = 0.5;
        governor.yp(Internal::XFLOW)  = 1.0;
        governor.yp(Internal::XTEMP)  = 1.0;

        const std::array<std::pair<Internal, RealT>, 7> expected{{
            {Internal::XVALVE, 2.5}, // -0.5 + (2 - 0.5) / 0.5
            {Internal::XFLOW, -7.0}, // -1 + (0.5 - 2) / 0.25
            {Internal::XTEMP, -1.5}, // -1 + (2 - 3) / 2
            {Internal::VLOAD, -0.5}, // -1 + 0.5 * (2 * 1 - 1)
            {Internal::VTEMP, -4.6}, // -4 + 0.6 + 0.5 * (0.6 - 3)
            {Internal::VLV, -1.0},   // -2 + 1
            {Internal::PMECH, -3.0}, // -2 * 1.5 + 2 - 2 * 1
        }};

        success *= governor.evaluateResidual() == 0;
        for (const auto& [row, value] : expected)
        {
          success *= matches(Utilities::enum_name(row), governor.f(row), value);
        }

        return success.report(__func__);
      }

      /// The low-value selector and the valve position limits.
      TestOutcome limits()
      {
        TestStatus success = true;

        Fixture governor(makeData());
        success *= governor.initialize() == 0;

        // The lower of the two fuel demands is selected.
        governor.y(Internal::VLV)    = 0.0;
        governor.y(Internal::VLOAD)  = 1.0;
        governor.y(Internal::VTEMP)  = 2.0;
        success                     *= governor.evaluateResidual() == 0;
        success                     *= matches("load demand", governor.f(Internal::VLV), 1.0);

        governor.y(Internal::VLOAD)  = 4.0;
        success                     *= governor.evaluateResidual() == 0;
        success                     *= matches("temperature demand", governor.f(Internal::VLV), 2.0);

        // The valve moves at its distance from the demand over T1 = 0.5.
        struct ValveCase
        {
          const char* label;
          RealT       valve;
          RealT       demand;
          RealT       expected;
        };

        const std::array<ValveCase, 4> valve_cases{{
            {"opening past Vmax", 2.0, 3.0, 0.0},
            {"closing from above Vmax", 2.0, 1.0, -2.0},
            {"closing past Vmin", -1.0, -2.0, 0.0},
            {"opening from below Vmin", -1.0, 0.0, 2.0},
        }};
        for (const auto& [label, valve, demand, expected] : valve_cases)
        {
          governor.y(Internal::XVALVE)  = valve;
          governor.y(Internal::VLV)     = demand;
          success                      *= governor.evaluateResidual() == 0;
          success                      *= matches(label, governor.f(Internal::XVALVE), expected);
        }

        // Equal limits fix the valve, whatever the demand.
        Fixture fixed_valve(makeFixedValveData());
        success                      *= fixed_valve.initialize() == 0;
        fixed_valve.y(Internal::VLV)  = 2.0;
        success                      *= fixed_valve.evaluateResidual() == 0;
        success                      *= matches("fixed valve", fixed_valve.f(Internal::XVALVE), 0.0);

        return success.report(__func__);
      }

      /// Each monitor reports its own variable.
      TestOutcome monitors()
      {
        TestStatus success = true;

        auto data = makeData();
        for (const auto variable : Utilities::enum_values<Monitors>())
        {
          data.monitored_variables.insert(variable);
        }

        Fixture governor(data);
        success                      *= governor.initialize() == 0;
        governor.y(Internal::PMECH)   = 1.0;
        governor.y(Internal::XVALVE)  = 2.0;
        governor.y(Internal::XFLOW)   = 3.0;
        governor.y(Internal::XTEMP)   = 4.0;
        governor.y(Internal::VLOAD)   = 5.0;
        governor.y(Internal::VTEMP)   = 6.0;
        success                      *= governor.monitoredValues() == std::vector<RealT>{1.0, 2.0, 3.0, 4.0, 5.0, 6.0};

        return success.report(__func__);
      }

    private:
      using Params   = PhasorDynamics::Governor::GastPtiParameters;
      using Initial  = PhasorDynamics::Governor::GastPtiInitialValues;
      using Inputs   = PhasorDynamics::Governor::GastPtiSignalInputs;
      using Internal = PhasorDynamics::Governor::GastPtiInternalVariables;
      using Monitors = PhasorDynamics::Governor::GastPtiMonitorableVariables;
      using Data     = PhasorDynamics::Governor::GastPtiData<RealT, IdxT>;
      using Fixture  = ComponentFixture<PhasorDynamics::Governor::GastPti,
                                        PhasorDynamics::Governor::GastPtiData,
                                        ScalarT>;

      /// Round values that make every equation easy to evaluate by hand. The
      /// turbine base is half the system base.
      static Data makeData()
      {
        Data data;
        data.parameters = {
            {Params::R, 0.5},
            {Params::T1, 0.5},
            {Params::T2, 0.25},
            {Params::T3, 2.0},
            {Params::At, 0.6},
            {Params::Kt, 0.5},
            {Params::Vmax, 1.0},
            {Params::Vmin, 0.0},
            {Params::Dturb, 2.0},
            {Params::Trate, 50.0},
        };
        data.initial_values = {{Initial::pmech, 0.15}, {Initial::speed, 0.1}};
        return data;
      }

      /// Equal valve limits at a fuel flow above the temperature limit
      static Data makeFixedValveData()
      {
        auto data                     = makeData();
        data.parameters[Params::Vmax] = 0.5;
        data.parameters[Params::Vmin] = 0.5;
        data.parameters[Params::At]   = 0.25;
        return data;
      }
    };
  } // namespace Testing
} // namespace GridKit
