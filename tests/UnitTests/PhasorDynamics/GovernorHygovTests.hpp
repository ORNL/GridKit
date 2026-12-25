#pragma once

#include <array>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include <GridKit/Model/PhasorDynamics/Governor/HYGOV/Hygov.hpp>
#include <GridKit/Model/VariableMonitorController.hpp>
#include <GridKit/Testing/TestHelpers.hpp>
#include <GridKit/Testing/Testing.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

#include "ComponentTests.hpp"

namespace GridKit
{
  namespace Testing
  {
    template <typename scalar_type, typename index_type>
    class GovernorHygovTests
    {
    public:
      using ScalarT = scalar_type;
      using IdxT    = index_type;
      using RealT   = typename PhasorDynamics::Component<ScalarT, IdxT>::RealT;

      GovernorHygovTests()  = default;
      ~GovernorHygovTests() = default;

      /// The tests every component must pass.
      TestingResults component()
      {
        return ComponentTests<PhasorDynamics::Governor::Hygov,
                              PhasorDynamics::Governor::HygovData>(makeData())
            .all();
      }

      /// Each documented condition on the parameters and ports is enforced.
      TestOutcome validation()
      {
        TestStatus success = true;

        const std::array<std::pair<Params, RealT>, 16> invalid_parameters{{
            {Params::Trate, 0.0},
            {Params::Rtemp, 0.0},
            {Params::Tr, -1.0},
            {Params::Tf, -1.0},
            {Params::Tg, -1.0},
            {Params::Tw, -1.0},
            {Params::Tn, -1.0},
            {Params::Tnp, -1.0},
            {Params::Velm, -1.0},
            {Params::At, 0.0},
            {Params::Dturb, -1.0},
            {Params::db1, -1.0},
            {Params::Hdam, 0.0},
            {Params::Gmin, 1.0},  // equal to Gmax
            {Params::Gmin, -1.0}, // before the first gate point
            {Params::Gmax, 2.0},  // past the last gate point
        }};
        for (const auto& [parameter, value] : invalid_parameters)
        {
          success *= rejects(makeData(), parameter, value);
        }

        success *= rejects(makeCurveData(), Params::Gv2, 1.0);  // gate points must increase
        success *= rejects(makeCurveData(), Params::Pgv2, 0.5); // power points must not fall

        // The curve must rise somewhere.
        auto level = makeCurveData();
        for (const auto point : {Params::Pgv1, Params::Pgv2, Params::Pgv3, Params::Pgv4})
        {
          level.parameters[point] = 0.0;
        }
        success *= rejects(level, Params::Pgv5, 0.0);

        Fixture no_system_base(makeData());
        no_system_base.model().setSystemBase(60.0, 0.0);
        success *= !no_system_base.model().verify().passed();

        // The pmech output is required, and a connected input needs a source.
        PhasorDynamics::Governor::Hygov<ScalarT, IdxT> unconnected(makeData());
        success *= !unconnected.verify().passed();
        for (const auto input : Utilities::enum_values<Inputs>())
        {
          PhasorDynamics::SignalNode<ScalarT, IdxT> no_source;
          Fixture                                   governor(makeData(), {input});
          governor.model().getPorts().in[input].connect(&no_source);
          success *= !governor.model().verify().passed();
        }

        return success.report(__func__);
      }

      /// Initialization finds the gate, flow and reference that deliver the
      /// given mechanical power, and rejects a start it cannot reproduce.
      TestOutcome operatingPoint()
      {
        TestStatus success = true;

        // Half gate gives half power. With a head of 4 the flow is 1, and the
        // turbine delivers 0.5 * 4 * (1 - 0.25) = 1.5 on its own base.
        Fixture governor(makeData());
        success *= governor.startsAtRest();
        success *= matches("C", governor.y(Internal::C), 0.5);
        success *= matches("G", governor.y(Internal::G), 0.5);
        success *= matches("PGV", governor.y(Internal::PGV), 0.5);
        success *= matches("Q", governor.y(Internal::Q), 1.0);
        success *= matches("H", governor.y(Internal::H), 4.0);
        success *= matches("PMECH", governor.y(Internal::PMECH), 0.75);

        // The reference and auxiliary power cover the droop of 0.5 * 0.5.
        success *= matches("pref", governor.signal(Inputs::pref), 0.1);
        success *= matches("paux", governor.signal(Inputs::paux), 0.025);

        // The warning and errors below are expected.
        const auto previous_verbosity = Utilities::Logger::verbosity();
        Utilities::Logger::setVerbosity(Utilities::Logger::Verbosity::NONE);

        // Zero time constants are raised to a floor.
        auto floored = makeData();
        for (const auto parameter : {Params::Tr, Params::Tf, Params::Tg, Params::Tw, Params::Tnp})
        {
          floored.parameters[parameter] = 0.0;
        }
        success *= Fixture(floored).startsAtRest();

        const std::array<std::pair<Initial, RealT>, 3> invalid_starts{{
            {Initial::pmech, -1.0}, // less than the closed gate delivers
            {Initial::pmech, 2.0},  // more than the open gate delivers
            {Initial::speed, 1.0},  // a moving machine
        }};
        for (const auto& [signal, value] : invalid_starts)
        {
          auto data                    = makeData();
          data.initial_values[signal]  = value;
          success                     *= Fixture(data).initialize() != 0;
        }

        // The half gate lies outside these limits.
        const std::array<std::pair<Params, RealT>, 2> invalid_limits{{
            {Params::Gmax, 0.25},
            {Params::Gmin, 0.75},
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
        governor.signal(Inputs::pref)  = 1.5;
        governor.signal(Inputs::paux)  = 0.5;

        governor.y(Internal::XN)      = 1.0;
        governor.y(Internal::XF)      = 2.0;
        governor.y(Internal::C)       = 0.5;
        governor.y(Internal::G)       = 0.25;
        governor.y(Internal::Q)       = 3.0;
        governor.y(Internal::OMEGADB) = 2.0;
        governor.y(Internal::EF)      = 3.0;
        governor.y(Internal::FC)      = 2.0;
        governor.y(Internal::RC)      = 1.5;
        governor.y(Internal::PGV)     = 2.0;
        governor.y(Internal::H)       = 3.0;
        governor.y(Internal::PMECH)   = 1.0;

        governor.yp(Internal::XN) = 0.25;
        governor.yp(Internal::XF) = 3.0;
        governor.yp(Internal::C)  = 0.25;
        governor.yp(Internal::G)  = 2.0;
        governor.yp(Internal::Q)  = 3.0;

        const std::array<std::pair<Internal, RealT>, 12> expected{{
            {Internal::XN, 0.25},      // -0.25 + (2 - 1) / 2
            {Internal::XF, 1.0},       // -3 + (3 - 2) / 0.25
            {Internal::C, 1.25},       // -0.25 + 1.5
            {Internal::G, -1.5},       // -2 + (0.5 - 0.25) / 0.5
            {Internal::Q, -2.5},       // -3 + (4 - 3) / 2
            {Internal::OMEGADB, -1.0}, // -2 + 1
            {Internal::EF, -0.75},     // -3 + 2 * (1.5 + 0.5) - (1 + 0.5 * (2 - 1)) - 0.5 * 0.5
            {Internal::FC, 3.5},       // -0.5 * 2 + 2 / 4 + (3 - 2) / 0.25
            {Internal::RC, -1.25},     // -1.5 + 0.25
            {Internal::PGV, -1.75},    // -2 + 0.25
            {Internal::H, 3.0},        // -3^2 + 3 * 2^2
            {Internal::PMECH, 2.0},    // -2 * 1 + 0.5 * 3 * (3 - 0.25) - 0.5 * 1 * 0.25
        }};

        success *= governor.evaluateResidual() == 0;
        for (const auto& [row, value] : expected)
        {
          success *= matches(Utilities::enum_name(row), governor.f(row), value);
        }

        return success.report(__func__);
      }

      /// The speed deadband, the gate rate limit, and the gate position limits.
      TestOutcome limits()
      {
        TestStatus success = true;

        auto data                     = makeData();
        data.parameters[Params::db1]  = 1.0;
        data.parameters[Params::Velm] = 1.0;
        Fixture governor(data);
        success *= governor.initialize() == 0;

        const std::array<Case, 3> deadband{{
            {"speed below the deadband", -2.0, -2.0},
            {"speed inside the deadband", 0.5, 0.0},
            {"speed above the deadband", 2.0, 2.0},
        }};
        for (const auto& [label, speed, expected] : deadband)
        {
          governor.signal(Inputs::speed)  = speed;
          success                        *= governor.evaluateResidual() == 0;
          success                        *= matches(label, governor.f(Internal::OMEGADB), expected);
        }

        const std::array<Case, 3> rate_limit{{
            {"rate below the limit", -2.0, -1.0},
            {"rate inside the limit", 0.5, 0.5},
            {"rate above the limit", 2.0, 1.0},
        }};
        for (const auto& [label, rate, expected] : rate_limit)
        {
          governor.y(Internal::FC)  = rate;
          success                  *= governor.evaluateResidual() == 0;
          success                  *= matches(label, governor.f(Internal::RC), expected);
        }

        governor.y(Internal::C) = 2.0;
        const std::array<Case, 2> above_gmax{{
            {"opening past Gmax", 1.0, 0.0},
            {"closing from above Gmax", -1.0, -1.0},
        }};
        for (const auto& [label, rate, expected] : above_gmax)
        {
          governor.y(Internal::RC)  = rate;
          success                  *= governor.evaluateResidual() == 0;
          success                  *= matches(label, governor.f(Internal::C), expected);
        }

        governor.y(Internal::C) = -1.0;
        const std::array<Case, 2> below_gmin{{
            {"closing past Gmin", -1.0, 0.0},
            {"opening from below Gmin", 1.0, 1.0},
        }};
        for (const auto& [label, rate, expected] : below_gmin)
        {
          governor.y(Internal::RC)  = rate;
          success                  *= governor.evaluateResidual() == 0;
          success                  *= matches(label, governor.f(Internal::C), expected);
        }

        return success.report(__func__);
      }

      /// Gate power follows the given curve, and initialization inverts it.
      TestOutcome gateCurve()
      {
        TestStatus success = true;

        Fixture governor(makeCurveData());
        success *= governor.initialize() == 0;

        // Halfway between two gate points the power is their average.
        governor.y(Internal::PGV) = 0.0;
        const std::array<Case, 5> midpoints{{
            {"segment 1", 0.5, 0.5},
            {"segment 2", 1.5, 2.0},
            {"segment 3", 2.5, 3.0},
            {"segment 4", 3.5, 3.5},
            {"segment 5", 4.5, 6.0},
        }};
        for (const auto& [label, gate, power] : midpoints)
        {
          governor.y(Internal::G)  = gate;
          success                 *= governor.evaluateResidual() == 0;
          success                 *= matches(label, governor.f(Internal::PGV), power);
        }

        // At the corners smoothing moves the curve the most. A power of 3 is
        // the flat segment, where any gate on it is a solution.
        for (const RealT power : {1.0, 3.0, 4.0})
        {
          auto data                            = makeCurveData();
          data.initial_values[Initial::pmech]  = power;
          success                             *= Fixture(data).startsAtRest();
        }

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
        success                     *= governor.initialize() == 0;
        governor.y(Internal::PMECH)  = 1.0;
        governor.y(Internal::XF)     = 2.0;
        governor.y(Internal::C)      = 3.0;
        governor.y(Internal::G)      = 4.0;
        governor.y(Internal::Q)      = 5.0;
        governor.y(Internal::H)      = 6.0;

        RealT                                     time = 0.0;
        std::stringstream                         output;
        Model::VariableMonitorController<ScalarT> monitor(time);
        monitor.addMonitor(governor.model().getMonitor());
        monitor.addSink({Model::VariableMonitorFormat::CSV}, output);
        monitor.start();
        monitor.print();
        monitor.stop();

        std::string header;
        std::string values;
        std::getline(output, header);
        std::getline(output, values);
        success *= Tokenizer<RealT>(values, ',')() == std::vector<RealT>{time, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0};

        return success.report(__func__);
      }

    private:
      using Params   = PhasorDynamics::Governor::HygovParameters;
      using Initial  = PhasorDynamics::Governor::HygovInitialValues;
      using Inputs   = PhasorDynamics::Governor::HygovSignalInputs;
      using Internal = PhasorDynamics::Governor::HygovInternalVariables;
      using Monitors = PhasorDynamics::Governor::HygovMonitorableVariables;
      using Data     = PhasorDynamics::Governor::HygovData<RealT, IdxT>;
      using Fixture  = ComponentFixture<PhasorDynamics::Governor::Hygov,
                                        PhasorDynamics::Governor::HygovData,
                                        ScalarT>;

      /// One input value and the result it must give
      struct Case
      {
        const char* label;
        RealT       value;
        RealT       expected;
      };

      /// Round values that make every equation easy to evaluate by hand. The
      /// turbine base is half the system base.
      static Data makeData()
      {
        Data data;
        data.parameters = {
            {Params::Trate, 50.0},
            {Params::Rperm, 0.5},
            {Params::Rtemp, 0.5},
            {Params::Tr, 4.0},
            {Params::Tf, 0.25},
            {Params::Tg, 0.5},
            {Params::Velm, 0.25},
            {Params::Gmax, 1.0},
            {Params::Gmin, 0.0},
            {Params::Tw, 2.0},
            {Params::At, 0.5},
            {Params::Dturb, 0.5},
            {Params::Qnl, 0.25},
            {Params::Tn, 1.0},
            {Params::Tnp, 2.0},
            {Params::db1, 0.01},
            {Params::Hdam, 4.0},
        };
        data.initial_values = {{Initial::pmech, 0.75}, {Initial::paux, 0.025}};
        return data;
      }

      /// A gate curve with a flat segment. Its points are 1 apart, so that the
      /// smoothing at one does not reach the middle of a segment. Unit gain,
      /// head and base with no no-load flow make pmech equal to gate power.
      static Data makeCurveData()
      {
        Data data;
        data.parameters = {
            {Params::Trate, 100.0},
            {Params::Tnp, 1.0},
            {Params::At, 1.0},
            {Params::Hdam, 1.0},
            {Params::Qnl, 0.0},
            {Params::Gmax, 5.0},
            {Params::Gv0, 0.0},
            {Params::Gv1, 1.0},
            {Params::Gv2, 2.0},
            {Params::Gv3, 3.0},
            {Params::Gv4, 4.0},
            {Params::Gv5, 5.0},
            {Params::Pgv0, 0.0},
            {Params::Pgv1, 1.0},
            {Params::Pgv2, 3.0},
            {Params::Pgv3, 3.0},
            {Params::Pgv4, 4.0},
            {Params::Pgv5, 8.0},
        };
        data.initial_values = {{Initial::pmech, 2.0}};
        return data;
      }

      /// The model does not accept the data with this parameter value.
      static bool rejects(Data data, Params parameter, RealT value)
      {
        data.parameters[parameter] = value;
        return configurationRejected([&]()
                                     { return Fixture(data).model().verify(); });
      }
    };
  } // namespace Testing
} // namespace GridKit
