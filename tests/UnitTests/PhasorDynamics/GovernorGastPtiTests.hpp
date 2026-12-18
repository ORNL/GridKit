#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <utility>
#include <variant>
#include <vector>

#include <GridKit/AutomaticDifferentiation/DependencyTracking/Variable.hpp>
#include <GridKit/CommonMath.hpp>
#include <GridKit/Definitions.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/GASTPTI/GastPti.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/GASTPTI/GastPtiData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/VariableMonitorController.hpp>
#include <GridKit/Testing/TestHelpers.hpp>
#include <GridKit/Testing/Testing.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>
#include <GridKit/Utilities/MapFromCsr.hpp>

namespace GridKit
{
  namespace Testing
  {
    using Log = ::GridKit::Utilities::Logger;

    template <typename scalar_type, typename index_type>
    class GovernorGastPtiTests
    {
    public:
      using ScalarT = scalar_type;
      using IdxT    = index_type;
      using RealT   = typename PhasorDynamics::Component<ScalarT, IdxT>::RealT;

      GovernorGastPtiTests()  = default;
      ~GovernorGastPtiTests() = default;

      // Smooth gates, base conversion, and time-constant scaling accumulate a
      // few floating-point operations beyond one machine epsilon.
      static constexpr RealT kTol =
          static_cast<RealT>(10.0) * std::numeric_limits<RealT>::epsilon();

      /// Construction, parameter types and domains, lifecycle, and signal linkage.
      TestOutcome validation()
      {
        TestStatus success = true;

        const auto previous_verbosity = Log::verbosity();
        // Suppress expected errors and warnings from the invalid cases below.
        // Use EVERYTHING to inspect those diagnostics.
        Log::setVerbosity(Log::Verbosity::NONE);

        PhasorDynamics::Governor::GastPti<ScalarT, IdxT> empty(Data{});
        success *= (empty.size() == static_cast<IdxT>(Utilities::enum_size<Internal>()));
        success *= (!empty.verify().passed()); // required pmech assignment is absent

        PhasorDynamics::Governor::GastPti<ScalarT, IdxT> configured(makeData());
        success *= (configured.size() == static_cast<IdxT>(Utilities::enum_size<Internal>()));
        success *= (configured.getMonitor() != nullptr);
        success *= (!configured.verify().passed()); // required pmech assignment is absent

        // Framework binding precedes model allocation; verification must not
        // inspect index maps until allocate() has sized them.
        typename GastPtiT::VectorT bound_y;
        typename GastPtiT::VectorT bound_yp;
        typename GastPtiT::VectorT bound_f;
        typename GastPtiT::VectorT bound_abs_tol;
        const auto                 bound_size = static_cast<IdxT>(Utilities::enum_size<Internal>());
        bound_y.resize(bound_size);
        bound_yp.resize(bound_size);
        bound_f.resize(bound_size);
        bound_abs_tol.resize(bound_size);
        PhasorDynamics::SignalNode<ScalarT, IdxT> bound_pmech;
        GastPtiT                                  bound(makeData());
        bound.getPorts().out.template get<SignalOutputs::pmech>().connect(&bound_pmech);
        success *= (bound.bind(bound_y, bound_yp, bound_f, bound_abs_tol, 0) == 0);
        success *= (bound.verify().passed());

        PhasorDynamics::Governor::GastPti<ScalarT, IdxT> minimal(makeMinimalData());
        success *= (!minimal.verify().passed()); // required pmech assignment is absent
        success *= (verifyData(makeData()).passed());
        success *= defaultsMatchDocumentedValues();

        auto missing_trate = makeMinimalData();
        missing_trate.parameters.erase(Params::Trate);
        success *= (!verifyData(missing_trate).passed());

        success *= invalidParameterCase(Params::R, 0.0);
        success *= invalidParameterCase(Params::R, -0.1);
        success *= invalidParameterCase(Params::T1, -0.1);
        success *= invalidParameterCase(Params::T2, -0.1);
        success *= invalidParameterCase(Params::T3, -0.1);
        success *= invalidParameterCase(Params::At, -0.1);
        success *= invalidParameterCase(Params::Kt, -0.1);
        success *= invalidParameterCase(Params::Vmin, 2.0); // above Vmax
        success *= invalidParameterCase(Params::Dturb, -0.1);
        success *= invalidParameterCase(Params::Trate, 0.0);
        success *= invalidParameterCase(Params::Trate, -1.0);

        const std::array<Params, 10> real_parameters{{
            Params::R,
            Params::T1,
            Params::T2,
            Params::T3,
            Params::At,
            Params::Kt,
            Params::Vmax,
            Params::Vmin,
            Params::Dturb,
            Params::Trate,
        }};
        for (const Params parameter : real_parameters)
        {
          success *= invalidParameterCase(parameter, std::numeric_limits<RealT>::quiet_NaN());
          success *= invalidParameterCase(parameter, std::numeric_limits<RealT>::infinity());
        }

        // A finite serialized rating that overflows its MW-to-VA conversion is
        // still an invalid component base.
        success *= invalidParameterCase(Params::Trate,
                                        std::numeric_limits<RealT>::max());
        success *= invalidParameterCase(Params::Trate,
                                        std::numeric_limits<RealT>::denorm_min());

        // Equal configured limits are valid; reversed limits are not.
        auto equal                      = makeData();
        equal.parameters[Params::Vmin]  = 0.5;
        equal.parameters[Params::Vmax]  = 0.5;
        success                        *= (verifyData(equal).passed());

        auto reversed                      = makeData();
        reversed.parameters[Params::Vmin]  = 0.6;
        reversed.parameters[Params::Vmax]  = 0.5;
        success                           *= (!verifyData(reversed).passed());

        // Narrow configured limits remain valid.
        auto narrow                      = makeData();
        narrow.parameters[Params::Vmax]  = 0.01;
        success                         *= (verifyData(narrow).passed());

        // Integer JSON values are accepted for real parameters; booleans are
        // not numeric.
        auto integer_real                      = makeData();
        integer_real.parameters[Params::Trate] = static_cast<IdxT>(50);
        Fixture<ScalarT> integer_fixture(integer_real);
        success *= integer_fixture.initialize();
        success *= stateMatches(integer_fixture.gastpti,
                                {{Internal::XFLOW, 0.8}},
                                "integer-valued component base");

        success *= invalidParameterCase(Params::T1, true);

        const std::array<RealT, 5> invalid_system_bases{{
            -100.0e6,
            ZERO<RealT>,
            std::numeric_limits<RealT>::denorm_min(),
            std::numeric_limits<RealT>::quiet_NaN(),
            std::numeric_limits<RealT>::infinity(),
        }};
        for (const RealT system_base : invalid_system_bases)
        {
          Fixture<ScalarT> invalid_base(makeData(), system_base);
          success *= (invalid_base.gastpti.allocate() == 0);
          success *= (!invalid_base.gastpti.verify().passed());
        }

        success *= unlinkedSignalRejected<External::speed>();
        success *= unlinkedSignalRejected<External::pref>();
        success *= aliasedSignalsRejected();

        Fixture<ScalarT> unallocated(makeData());
        success *= (unallocated.gastpti.initialize() != 0);

        struct TimeConstantCase
        {
          RealT value;
          RealT expected_residual;
        };

        const std::array<TimeConstantCase, 4> time_constant_cases{{
            {0.0, 1.0},
            {0.0005, 1.0},
            {0.001, 1.0},
            {0.002, 0.5},
        }};
        for (const auto& test_case : time_constant_cases)
        {
          auto time_data                   = makeData();
          time_data.parameters[Params::T1] = test_case.value;
          time_data.parameters[Params::T2] = test_case.value;
          time_data.parameters[Params::T3] = test_case.value;

          Fixture<ScalarT> time_fixture(time_data);
          success *= time_fixture.initialize();
          setState(time_fixture.gastpti,
                   {{Internal::XVALVE, 0.401},
                    {Internal::XFLOW, 0.4},
                    {Internal::XTEMP, 0.399},
                    {Internal::VLV, 0.402}});
          success *= (time_fixture.evaluate() == 0);
          success *= residualsMatch(
              time_fixture.gastpti,
              {{Internal::XVALVE, test_case.expected_residual},
               {Internal::XFLOW, test_case.expected_residual},
               {Internal::XTEMP, test_case.expected_residual}},
              "in-place time-constant floor boundary");
        }

        Log::setVerbosity(previous_verbosity);
        return success.report(__func__);
      }

      /// Check the supplied boundary values, steady state, and monitors.
      TestOutcome initializationAndSignals()
      {
        TestStatus success = true;

        auto data                      = makeData();
        data.parameters[Params::Trate] = 50.0;

        Fixture<ScalarT> fixture(data);
        fixture.attachAllInputs();
        success *= fixture.initialize();
        success *= (fixture.gastpti.tagDifferentiable() == 0);
        success *= (fixture.evaluate() == 0);

        const auto* y  = fixture.gastpti.y().getData();
        success       *= scalarMatches(y[index(Internal::XVALVE)], 0.8, "XVALVE on component base");
        success       *= scalarMatches(y[index(Internal::XFLOW)], 0.8, "XFLOW on component base");
        success       *= scalarMatches(y[index(Internal::XTEMP)], 0.8, "XTEMP on component base");
        success       *= scalarMatches(y[index(Internal::VLOAD)], 0.8, "VLOAD behind the LV gate");
        success       *= scalarMatches(y[index(Internal::VTEMP)], 2.36, "VTEMP at the temperature limit");
        success       *= scalarMatches(y[index(Internal::VLV)], 0.8, "VLV at the fuel flow");
        success       *= scalarPreserved(fixture.pmech(), 0.4, "preserved pmech value");

        success *= scalarPreserved(fixture.input(index(External::speed)),
                                   0.0,
                                   "preserved omega input");
        success *= scalarMatches(fixture.input(index(External::pref)), 0.4, "supplied pref");

        RealT                                     time = 0.0;
        Model::VariableMonitorController<ScalarT> monitor(time);
        monitor.addMonitor(fixture.gastpti.getMonitor());
        std::stringstream monitor_output;
        monitor.addSink({Model::VariableMonitorFormat::CSV}, monitor_output);
        monitor.start();
        monitor.print();
        monitor.stop();

        std::string monitor_header;
        std::string monitor_values;
        std::getline(monitor_output, monitor_header);
        std::getline(monitor_output, monitor_values);
        success              *= (monitor_header == "t,GastPti_gastpti_test_pmech,"
                                                   "GastPti_gastpti_test_xvalve,"
                                                   "GastPti_gastpti_test_xflow,"
                                                   "GastPti_gastpti_test_xtemp,"
                                                   "GastPti_gastpti_test_vload,"
                                                   "GastPti_gastpti_test_vtemp");
        const auto monitored  = Tokenizer<RealT>(monitor_values, ',')();
        if (monitored.size() == 7)
        {
          success *= scalarMatches(monitored[1], 0.4, "monitored pmech");
          success *= scalarMatches(monitored[2], 0.8, "monitored xvalve");
          success *= scalarMatches(monitored[3], 0.8, "monitored xflow");
          success *= scalarMatches(monitored[4], 0.8, "monitored xtemp");
          success *= scalarMatches(monitored[5], 0.8, "monitored vload");
          success *= scalarMatches(monitored[6], 2.36, "monitored vtemp");
        }
        else
        {
          std::cout << "GASTPTI monitor emitted " << monitored.size()
                    << " values instead of 7\n";
          success = false;
        }

        for (size_t i = 0; i < static_cast<size_t>(fixture.gastpti.size()); ++i)
        {
          const bool expected = i <= index(Internal::XTEMP);
          if (fixture.gastpti.tag()[i] != expected)
          {
            std::cout << "GASTPTI differentiability tag " << i << " mismatch\n";
            success = false;
          }
        }
        success *= allResidualsZero(fixture.gastpti);

        // A system-base reference step lands on the droop row scaled by the
        // base ratio.
        fixture.input(index(External::pref))  = 0.5; // the supplied 0.4 plus a 0.1 step
        success                              *= (fixture.evaluate() == 0);
        success                              *= residualsMatch(fixture.gastpti,
                                                               {{Internal::VLOAD, 0.01}},
                                  "reference step on the component base");

        // GridKit deliberately leaves references above At uncapped.
        fixture.input(index(External::pref))  = 1.1; // 2.2 on component base; At = 2.0
        success                              *= (fixture.evaluate() == 0);
        success                              *= residualsMatch(fixture.gastpti,
                                                               {{Internal::VLOAD, 0.07}},
                                  "uncapped reference above At");

        // Unattached ports retain their supplied initial values.
        Fixture<ScalarT> fallback(data);
        success *= fallback.initialize();
        success *= (fallback.evaluate() == 0);
        success *= allResidualsZero(fallback.gastpti);

        constexpr RealT initial_pmech       = 0.4;
        constexpr RealT system_to_component = 2.0;
        constexpr RealT component_to_system = ONE<RealT> / system_to_component;
        constexpr RealT droop               = 0.05;
        constexpr RealT temperature_limit   = 2.0;
        constexpr RealT temperature_gain    = 0.3;
        constexpr RealT turbine_damping     = 0.1;

        const std::array<RealT, 2> speed_cases{{0.05, -0.05}};
        for (const RealT omega : speed_cases)
        {
          const RealT xflow = system_to_component * initial_pmech
                              + turbine_damping * omega;
          const RealT vtemp = temperature_limit
                              + temperature_gain * (temperature_limit - xflow);

          Fixture<ScalarT> speed_fixture(withInitialValues(data, initial_pmech, component_to_system * (xflow + omega / droop), omega));
          speed_fixture.attachAllInputs();
          success             *= speed_fixture.initialize();
          success             *= stateMatches(speed_fixture.gastpti,
                                              {{Internal::XVALVE, xflow},
                                               {Internal::XFLOW, xflow},
                                               {Internal::XTEMP, xflow},
                                               {Internal::VTEMP, vtemp},
                                               {Internal::VLV, xflow}},
                                  "signed nonzero-speed initialization");
          success             *= scalarPreserved(speed_fixture.pmech(),
                                     initial_pmech,
                                     "signed-speed pmech preservation");
          success             *= scalarPreserved(speed_fixture.input(index(External::speed)),
                                     omega,
                                     "signed-speed input preservation");
          const auto* speed_y  = speed_fixture.gastpti.y().getData();
          const RealT vload    = static_cast<RealT>(speed_y[index(Internal::VLOAD)]);
          const RealT pref     = component_to_system * (vload + omega / droop);
          success             *= scalarMatches(speed_fixture.input(index(External::pref)),
                                   pref,
                                   "signed-speed pref input");
          success             *= (speed_fixture.evaluate() == 0);
          success             *= allResidualsZero(speed_fixture.gastpti);
        }

        return success.report(__func__);
      }

      TestOutcome initializationDomain()
      {
        TestStatus success  = true;
        const auto rejected = [&](const Data& data)
        {
          Fixture<ScalarT> fixture(data);
          fixture.attachAllInputs();
          auto& model  = fixture.gastpti;
          success     *= (model.allocate() == 0);
          model.y().setToConst(ScalarT{3.0});
          model.yp().setToConst(ScalarT{4.0});
          const auto y  = copyVector(model.y());
          const auto yp = copyVector(model.yp());

          success *= (model.initialize() != 0);
          success *= (y == copyVector(model.y()));
          success *= (yp == copyVector(model.yp()));
        };

        rejected(withInitialValues(makeData(), -0.2, -0.2));
        rejected(withInitialValues(makeData(), 1.5, 1.5));
        rejected(withInitialValues(makeData(), 0.4, 0.1));
        rejected(withInitialValues(makeResidualData(), std::numeric_limits<RealT>::max(), 0.4));

        auto overflow                      = makeResidualData();
        overflow.parameters[Params::Dturb] = std::numeric_limits<RealT>::max();
        rejected(withInitialValues(overflow, 0.4, 0.4, 2.0));

        for (RealT value : {std::numeric_limits<RealT>::quiet_NaN(),
                            std::numeric_limits<RealT>::infinity(),
                            -std::numeric_limits<RealT>::infinity()})
        {
          success *= configurationRejected([&]()
                                           { return verifyData(withInitialValues(makeData(), value, 0.4)); });
          success *= configurationRejected([&]()
                                           { return verifyData(withInitialValues(makeData(), 0.4, 0.4, value)); });
        }

        Fixture<ScalarT> zero(withInitialValues(makeData(), 0.0, 0.0));
        success *= zero.initialize();
        success *= (zero.evaluate() == 0);
        success *= allResidualsZero(zero.gastpti);
        return success.report(__func__);
      }

      TestOutcome initializationExactness()
      {
        TestStatus       success = true;
        Fixture<ScalarT> repeat(makeData());
        repeat.attachAllInputs();
        success          *= repeat.initialize();
        const auto state  = copyVector(repeat.gastpti.y());

        repeat.input(index(External::pref)) = 99.0;
        repeat.gastpti.y().getData()[0]     = 20.0;
        repeat.gastpti.yp().getData()[0]    = 1.0;
        repeat.gastpti.y().setDataUpdated();
        repeat.gastpti.yp().setDataUpdated();
        success *= (repeat.gastpti.initialize() == 0);
        success *= (repeat.input(index(External::pref)) == 99.0);
        success *= (state == copyVector(repeat.gastpti.y()));
        success *= (repeat.gastpti.yp().getData()[0] == 0.0);

        constexpr RealT initial_flow        = 0.8;
        constexpr RealT system_to_component = 2.0;
        constexpr RealT initial_pmech       = initial_flow / system_to_component;
        constexpr RealT temperature_gain    = 0.4;
        constexpr RealT temperature_margin  = 1.0e-4;

        auto data                   = makeResidualData();
        data.parameters[Params::Kt] = temperature_gain;
        data.parameters[Params::At] =
            initial_flow + temperature_margin / (ONE<RealT> + temperature_gain);

        constexpr RealT  initial_pref = 0.40779516135156124;
        Fixture<ScalarT> fixture(withInitialValues(data, initial_pmech, initial_pref));
        fixture.attachAllInputs();
        success *= fixture.initialize();
        success *= stateMatches(fixture.gastpti,
                                {{Internal::VTEMP, initial_flow + temperature_margin},
                                 {Internal::VLV, initial_flow}},
                                "near-gate initialization");

        const auto* y     = fixture.gastpti.y().getData();
        const RealT vload = static_cast<RealT>(y[index(Internal::VLOAD)]);
        const RealT vtemp = static_cast<RealT>(y[index(Internal::VTEMP)]);
        if (!(vload > vtemp))
        {
          std::cout << "GASTPTI near-gate initialization selected the wrong demand side\n";
          success = false;
        }
        success *= (fixture.evaluate() == 0);
        success *= allResidualsZero(fixture.gastpti);

        // A very large but finite temperature margin must not erase the
        // ordinary-sized load demand through catastrophic cancellation.
        // With Kt = 0, the exact initialized load demand remains xF0 = 0.8.
        auto large_margin_data                   = makeResidualData();
        large_margin_data.parameters[Params::At] = 1.0e16;
        large_margin_data.parameters[Params::Kt] = 0.0;
        Fixture<ScalarT> large_margin(large_margin_data);
        large_margin.attachAllInputs();
        success *= large_margin.initialize();
        success *= stateMatches(large_margin.gastpti,
                                {{Internal::VLOAD, 0.8},
                                 {Internal::VLV, 0.8}},
                                "large finite temperature margin");
        success *= (large_margin.evaluate() == 0);
        success *= allResidualsZero(large_margin.gastpti);

        return success.report(__func__);
      }

      /// A fixed numerical answer key for all seven GASTPTI equations. The
      /// expected values are literals, not a second implementation of GASTPTI.
      TestOutcome residualEquations()
      {
        TestStatus success = true;

        Fixture<ScalarT> fixture(makeResidualData());
        fixture.attachAllInputs();
        success *= fixture.initialize();

        setAnswerKeyInputs(fixture);
        setAnswerKeyState(fixture.gastpti);
        success *= (fixture.evaluate() == 0);

        // The state is chosen so every documented equation has a readable answer.
        const std::array<VariableValue, Utilities::enum_size<Internal>()> expected{{
            {Internal::XVALVE, 0.19},
            {Internal::XFLOW, 0.22},
            {Internal::XTEMP, 0.07},
            {Internal::VLOAD, -0.0326},
            {Internal::VTEMP, 1.0},
            {Internal::VLV, 0.15},
            {Internal::PMECH, -0.1424},
        }};

        success *= (static_cast<size_t>(fixture.gastpti.getResidual().getSize()) == expected.size());
        success *= residualsMatch(fixture.gastpti, expected);

        return success.report(__func__);
      }

      /// Valve anti-windup, speed/damping signs, and adjusted Normal limits.
      TestOutcome governorControl()
      {
        TestStatus success = true;

        // Both response limits block outward motion and admit restoring motion.
        struct AntiWindupCase
        {
          const char* label;
          RealT       xvalve;
          RealT       vlv;
          RealT       expected;
        };

        const std::array<AntiWindupCase, 4> antiwindup_cases{{
            {"Vmax blocks an outward valve rate", 1.6, 1.85, 0.0},
            {"Vmin blocks an outward valve rate", -0.45, -0.7, 0.0},
            {"Vmax admits a restoring valve rate", 1.6, 1.25, -1.0},
            {"Vmin admits a restoring valve rate", -0.45, -0.1, 1.0},
        }};
        for (const auto& test_case : antiwindup_cases)
        {
          Fixture<ScalarT> antiwindup(makeResidualData());
          antiwindup.attachAllInputs();
          success *= antiwindup.initialize();
          setState(antiwindup.gastpti,
                   {{Internal::XVALVE, test_case.xvalve}, {Internal::VLV, test_case.vlv}});
          setDerivative(antiwindup.gastpti, {{Internal::XVALVE, 0.0}});
          success *= (antiwindup.evaluate() == 0);
          success *= residualsMatch(antiwindup.gastpti,
                                    {{Internal::XVALVE, test_case.expected}},
                                    test_case.label);
        }

        // A speed deviation enters the droop and turbine-damping rows.
        Fixture<ScalarT> speed_step(makeResidualData());
        speed_step.attachAllInputs();
        success                                  *= speed_step.initialize();
        speed_step.input(index(External::speed))  = 0.05;
        success                                  *= (speed_step.evaluate() == 0);
        success                                  *= residualsMatch(speed_step.gastpti,
                                                                   {{Internal::VLOAD, -0.05},
                                                                    {Internal::PMECH, -0.006}},
                                  "speed deviation in the droop and damping rows");

        // Test anti-windup at both configured valve limits.
        constexpr RealT valve_time_constant = 0.35;
        constexpr RealT boundary_weight     = 0.5;
        constexpr RealT command_magnitude   = 0.25;
        constexpr RealT rated_pmech         = 0.55;

        auto response_data                   = makeResidualData();
        response_data.parameters[Params::T1] = valve_time_constant;

        struct BoundaryCase
        {
          const char* label;
          RealT       pmech;
          RealT       command;
        };

        const std::array<BoundaryCase, 2> boundary_cases{{
            {"configured upper response boundary", rated_pmech, command_magnitude},
            {"configured lower response boundary", 0.025, -command_magnitude},
        }};
        for (const auto& test_case : boundary_cases)
        {
          Fixture<ScalarT> response(withInitialValues(response_data, test_case.pmech, test_case.pmech));
          response.attachAllInputs();
          success *= response.initialize();

          const RealT boundary = static_cast<RealT>(
              response.gastpti.y().getData()[index(Internal::XVALVE)]);
          setState(response.gastpti,
                   {{Internal::XVALVE, boundary},
                    {Internal::VLV, boundary + test_case.command}});
          setDerivative(response.gastpti,
                        {{Internal::XVALVE, ZERO<RealT>}});
          success *= (response.evaluate() == 0);

          const RealT expected =
              boundary_weight * test_case.command / valve_time_constant;
          success *= residualsMatch(response.gastpti,
                                    {{Internal::XVALVE, expected}},
                                    test_case.label);
        }

        return success.report(__func__);
      }

      /// The smooth LV gate on both demand sides and at demand equality, plus
      /// the exhaust-temperature feedback row.
      TestOutcome temperatureLimiting()
      {
        TestStatus success = true;

        // The smooth LV gate with the load demand below, above, and equal to
        // the temperature demand.
        struct GateCase
        {
          const char* label;
          RealT       vload;
          RealT       vtemp;
        };

        const std::array<GateCase, 3> gate_cases{{
            {"the load demand wins the LV gate", 0.3, 1.5},
            {"the temperature demand wins the LV gate", 1.5, 0.3},
            {"equal demands split the smooth LV gate", 0.9, 0.9},
        }};
        for (const auto& test_case : gate_cases)
        {
          Fixture<ScalarT> gate(makeResidualData());
          gate.attachAllInputs();
          success *= gate.initialize();
          setState(gate.gastpti,
                   {{Internal::VLOAD, test_case.vload},
                    {Internal::VTEMP, test_case.vtemp},
                    {Internal::VLV, 0.0}});
          success *= (gate.evaluate() == 0);
          const RealT expected =
              static_cast<RealT>(Math::min(test_case.vload, test_case.vtemp));
          success *= residualsMatch(gate.gastpti,
                                    {{Internal::VLV, expected}},
                                    test_case.label);
        }

        // The exhaust-temperature feedback drives the temperature demand.
        Fixture<ScalarT> feedback(makeResidualData());
        feedback.attachAllInputs();
        success *= feedback.initialize();
        setState(feedback.gastpti,
                 {{Internal::XTEMP, 0.9}, {Internal::VTEMP, 1.1}});
        success *= (feedback.evaluate() == 0);
        success *= residualsMatch(feedback.gastpti,
                                  {{Internal::VTEMP, 1.06}},
                                  "temperature feedback");

        // At equality, the smooth low-value selector splits its sensitivity
        // evenly between the two demand signals.
        Fixture<DependencyTracking::Variable> selector(makeResidualData());
        selector.attachAllInputs();
        success *= selector.initialize();
        setState(selector.gastpti,
                 {{Internal::VLOAD, 0.9},
                  {Internal::VTEMP, 0.9},
                  {Internal::VLV, 0.7}});
        numberVariables(selector);
        success *= (selector.evaluate() == 0);

        const DependencyTracking::Variable::DependencyMap expected{
            {2 * index(Internal::VLOAD), 0.5}, // @todo Remove these
            {2 * index(Internal::VTEMP), 0.5}, // @todo Remove these
            {2 * index(Internal::VLV), -1.0},  // @todo Remove these
        };
        success *= jacobianRowMatches(
            selector.gastpti.getResidual().getData()[index(Internal::VLV)].getDependencies(),
            expected,
            index(Internal::VLV),
            "selector equality");

        return success.report(__func__);
      }

#ifdef GRIDKIT_ENABLE_ENZYME
      /// Enzyme and dependency tracking agree row-for-row across selector,
      /// anti-windup, and collapsed-limit configurations.
      TestOutcome jacobian()
      {
        TestStatus success = true;

        constexpr RealT initial_pmech    = 0.4;
        constexpr RealT rated_pmech      = 0.55;
        constexpr RealT boundary_command = 0.25;
        constexpr RealT collapsed_limit  = 0.8;

        const auto data = makeResidualData();

        const auto compare = [&](const Data&                          case_data,
                                 RealT                                pmech,
                                 const char*                          context,
                                 std::initializer_list<VariableValue> overrides)
        {
          const auto dependency_jacobian =
              dependencyTrackingJacobian(case_data, pmech, success, overrides);
          const auto enzyme_jacobian =
              enzymeJacobian(case_data, pmech, success, overrides);

          success *= jacobianMatches(enzyme_jacobian,
                                     dependency_jacobian,
                                     context,
                                     kTol);
        };

        compare(data,
                initial_pmech,
                "load-limited Enzyme versus dependency tracking",
                {});
        compare(data,
                initial_pmech,
                "temperature-limited Enzyme versus dependency tracking",
                {{Internal::VLOAD, 1.5}, {Internal::VTEMP, 0.3}});
        compare(data,
                initial_pmech,
                "equal-selector Enzyme versus dependency tracking",
                {{Internal::VLOAD, 0.9}, {Internal::VTEMP, 0.9}});
        compare(data,
                initial_pmech,
                "blocked-response Enzyme versus dependency tracking",
                {{Internal::XVALVE, 1.6}, {Internal::VLV, 1.85}});
        compare(data,
                initial_pmech,
                "restoring-response Enzyme versus dependency tracking",
                {{Internal::XVALVE, 1.6}, {Internal::VLV, 1.35}});

        compare(data, rated_pmech, "upper boundary Enzyme versus dependency tracking", {{Internal::XVALVE, 1.1}, {Internal::VLV, 1.1 + boundary_command}});

        auto collapsed_data                     = data;
        collapsed_data.parameters[Params::Vmin] = collapsed_limit;
        collapsed_data.parameters[Params::Vmax] = collapsed_limit;
        compare(collapsed_data, initial_pmech, "collapsed Enzyme versus dependency tracking", {});

        return success.report(__func__);
      }
#endif

    private:
      using GastPtiT      = PhasorDynamics::Governor::GastPti<ScalarT, IdxT>;
      using Data          = PhasorDynamics::Governor::GastPtiData<RealT, IdxT>;
      using Params        = typename Data::Parameters;
      using Mon           = typename Data::MonitorableVariables;
      using Internal      = PhasorDynamics::Governor::GastPtiInternalVariables;
      using External      = typename Data::SignalInputs;
      using SignalInputs  = typename Data::SignalInputs;
      using SignalOutputs = typename Data::SignalOutputs;

      static constexpr size_t index(Internal variable)
      {
        return static_cast<size_t>(variable);
      }

      static constexpr size_t index(External variable)
      {
        return static_cast<size_t>(variable);
      }

      struct VariableValue
      {
        Internal variable;
        RealT    value;
      };

      /// Owns the GASTPTI model, the assigned mechanical-power node, and the
      /// attached input nodes. Signal storage is declared before the model so
      /// every referenced node outlives GASTPTI. Copying would invalidate the
      /// model and signal-node pointers.
      template <typename T>
      class Fixture
      {
      private:
        std::array<T, Utilities::enum_size<External>()>                                   input_values_{};
        std::array<IdxT, Utilities::enum_size<External>()>                                input_indices_{};
        std::array<PhasorDynamics::SignalNode<T, IdxT>, Utilities::enum_size<External>()> input_nodes_{};

        PhasorDynamics::SignalNode<T, IdxT> pmech_node_;

      public:
        explicit Fixture(const Data& data, RealT system_va_base = 100.0e6)
          : gastpti(data)
        {
          if (!data.initial_values.empty())
          {
            using IV                      = typename Data::InitialValues;
            input(index(External::speed)) = std::get<RealT>(data.initial_values.at(IV::speed));
            input(index(External::pref))  = std::get<RealT>(data.initial_values.at(IV::pref));
          }

          gastpti.setSystemBase(60.0, system_va_base);
          gastpti.getPorts().out.template get<SignalOutputs::pmech>().connect(&pmech_node_);
        }

        Fixture(const Fixture&)            = delete;
        Fixture& operator=(const Fixture&) = delete;

        /// Attach fixture-owned storage to every external input.
        void attachAllInputs()
        {
          const IdxT external_index_base = gastpti.size();

          for (auto variant : Utilities::enum_values<External>())
          {
            const auto port      = static_cast<size_t>(variant);
            input_indices_[port] = external_index_base + static_cast<IdxT>(port);
            input_nodes_[port].link(&input_values_[port], &input_indices_[port]);
          }

          gastpti.getPorts().in.template get<SignalInputs::speed>().connect(
              &input_nodes_[index(External::speed)]);
          gastpti.getPorts().in.template get<SignalInputs::pref>().connect(
              &input_nodes_[index(External::pref)]);
        }

        bool initialize()
        {
          return gastpti.allocate() == 0 && gastpti.initialize() == 0;
        }

        int evaluate()
        {
          return gastpti.evaluateResidual();
        }

        T pmech() const
        {
          return pmech_node_.read();
        }

        T& input(size_t port)
        {
          return input_values_[port];
        }

        IdxT inputIndex(size_t port) const
        {
          return input_indices_[port];
        }

        PhasorDynamics::Governor::GastPti<T, IdxT> gastpti;
      };

      static Data withInitialValues(Data data, RealT pmech, RealT pref, RealT speed = 0.0)
      {
        using IV            = typename Data::InitialValues;
        data.initial_values = {{IV::pmech, pmech}, {IV::pref, pref}, {IV::speed, speed}};
        return data;
      }

      Data makeMinimalData() const
      {
        Data data;
        data.device_class              = "GastPti";
        data.disambiguation_string     = "gastpti_test";
        data.parameters[Params::Trate] = 100.0;
        data.monitored_variables.insert(Mon::pmech);
        data.monitored_variables.insert(Mon::xvalve);
        data.monitored_variables.insert(Mon::xflow);
        data.monitored_variables.insert(Mon::xtemp);
        data.monitored_variables.insert(Mon::vload);
        data.monitored_variables.insert(Mon::vtemp);
        return data;
      }

      Data makeExplicitDefaultData() const
      {
        auto data = makeMinimalData();

        // These are the documented defaults, spelled out parameter by
        // parameter.
        data.parameters[Params::R]     = 0.05;
        data.parameters[Params::T1]    = 0.4;
        data.parameters[Params::T2]    = 0.1;
        data.parameters[Params::T3]    = 3.0;
        data.parameters[Params::At]    = 1.0;
        data.parameters[Params::Kt]    = 2.0;
        data.parameters[Params::Vmax]  = 1.0;
        data.parameters[Params::Vmin]  = 0.0;
        data.parameters[Params::Dturb] = 0.0;
        data.parameters[Params::Trate] = 100.0;
        return data;
      }

      Data makeData() const
      {
        auto data = makeMinimalData();

        // Finite nondefault values used by routine fixtures.
        data.parameters[Params::R]     = 0.05;
        data.parameters[Params::T1]    = 0.4;
        data.parameters[Params::T2]    = 0.5;
        data.parameters[Params::T3]    = 0.25;
        data.parameters[Params::At]    = 2.0;
        data.parameters[Params::Kt]    = 0.3;
        data.parameters[Params::Vmax]  = 1.2;
        data.parameters[Params::Vmin]  = 0.0;
        data.parameters[Params::Dturb] = 0.1;
        data.parameters[Params::Trate] = 100.0;
        return withInitialValues(std::move(data), 0.4, 0.4);
      }

      Data makeResidualData() const
      {
        auto data = makeData();

        // Dynamic-response parameters: every gain, lag, and limit is
        // nontrivial and the power bases differ.
        data.parameters[Params::Trate] = 50.0;
        data.parameters[Params::R]     = 0.06;
        data.parameters[Params::T1]    = 0.35;
        data.parameters[Params::T2]    = 0.45;
        data.parameters[Params::T3]    = 2.2;
        data.parameters[Params::At]    = 1.8;
        data.parameters[Params::Kt]    = 0.4;
        data.parameters[Params::Vmax]  = 1.1;
        data.parameters[Params::Vmin]  = 0.05;
        data.parameters[Params::Dturb] = 0.12;
        return data;
      }

      /// The external inputs the residual answer key is evaluated against.
      template <typename T>
      void setAnswerKeyInputs(Fixture<T>& fixture) const
      {
        fixture.input(index(External::speed)) = static_cast<T>(0.02);
        fixture.input(index(External::pref))  = static_cast<T>(0.31);
      }

      /// The rich state shared by the residual answer key and the Jacobian
      /// comparison. Every row is distinct so a swapped index cannot pass.
      template <typename T>
      void setAnswerKeyState(PhasorDynamics::Governor::GastPti<T, IdxT>& gastpti) const
      {
        setState(gastpti,
                 {{Internal::XVALVE, 0.61},
                  {Internal::XFLOW, 0.52},
                  {Internal::XTEMP, 0.3},
                  {Internal::VLOAD, 0.83},
                  {Internal::VTEMP, 1.4},
                  {Internal::VLV, 0.68},
                  {Internal::PMECH, 0.33}});
        setDerivative(gastpti,
                      {{Internal::XVALVE, 0.01},
                       {Internal::XFLOW, -0.02},
                       {Internal::XTEMP, 0.03}});
      }

      /// Omitting every optional parameter must give exactly the model built
      /// from the defaults the README documents, at rest and under load.
      bool defaultsMatchDocumentedValues() const
      {
        Fixture<ScalarT> implicit_defaults(withInitialValues(makeMinimalData(), 0.3, 0.3));
        Fixture<ScalarT> explicit_defaults(withInitialValues(makeExplicitDefaultData(), 0.3, 0.3));
        implicit_defaults.attachAllInputs();
        explicit_defaults.attachAllInputs();

        bool success = implicit_defaults.initialize()
                       && explicit_defaults.initialize();
        if (!success)
        {
          std::cout << "GASTPTI documented-default comparison failed to initialize\n";
          return false;
        }

        if (implicit_defaults.evaluate() != 0)
        {
          success = false;
        }
        if (explicit_defaults.evaluate() != 0)
        {
          success = false;
        }
        if (!vectorUnchanged(implicit_defaults.gastpti.y(),
                             copyVector(explicit_defaults.gastpti.y()),
                             "documented-default state"))
        {
          success = false;
        }
        if (!vectorUnchanged(implicit_defaults.gastpti.yp(),
                             copyVector(explicit_defaults.gastpti.yp()),
                             "documented-default derivative"))
        {
          success = false;
        }
        if (!vectorUnchanged(implicit_defaults.gastpti.getResidual(),
                             copyVector(explicit_defaults.gastpti.getResidual()),
                             "documented-default residual"))
        {
          success = false;
        }

        setAnswerKeyInputs(implicit_defaults);
        setAnswerKeyInputs(explicit_defaults);
        setAnswerKeyState(implicit_defaults.gastpti);
        setAnswerKeyState(explicit_defaults.gastpti);
        if (implicit_defaults.evaluate() != 0)
        {
          success = false;
        }
        if (explicit_defaults.evaluate() != 0)
        {
          success = false;
        }
        if (!vectorUnchanged(implicit_defaults.gastpti.getResidual(),
                             copyVector(explicit_defaults.gastpti.getResidual()),
                             "documented-default dynamic residual"))
        {
          success = false;
        }
        return success;
      }

      template <typename ValueT>
      bool invalidParameterCase(Params parameter, ValueT value) const
      {
        auto data                  = makeData();
        data.parameters[parameter] = value;
        return configurationRejected([&]()
                                     { return verifyData(data); });
      }

      Model::ConfigurationChecks verifyData(const Data& data) const
      {
        PhasorDynamics::SignalNode<ScalarT, IdxT>        pmech;
        PhasorDynamics::Governor::GastPti<ScalarT, IdxT> model(data);
        model.getPorts().out.template get<SignalOutputs::pmech>().connect(&pmech);
        return model.verify();
      }

      template <External variable>
      bool unlinkedSignalRejected() const
      {
        PhasorDynamics::SignalNode<ScalarT, IdxT>        unlinked_node;
        PhasorDynamics::SignalNode<ScalarT, IdxT>        pmech_node;
        PhasorDynamics::Governor::GastPti<ScalarT, IdxT> model(makeData());
        model.getPorts().out.template get<SignalOutputs::pmech>().connect(&pmech_node);
        model.getPorts().in.template get<variable>().connect(&unlinked_node);
        return !model.verify().passed();
      }

      bool aliasedSignalsRejected() const
      {
        using ModelT = PhasorDynamics::Governor::GastPti<ScalarT, IdxT>;
        using NodeT  = PhasorDynamics::SignalNode<ScalarT, IdxT>;

        bool success = true;

        NodeT  pmech_pref;
        ModelT pref_alias(makeData());
        pref_alias.getPorts().out.template get<SignalOutputs::pmech>().connect(&pmech_pref);
        pref_alias.getPorts().in.template get<SignalInputs::pref>().connect(&pmech_pref);
        if (pref_alias.allocate() != 0)
        {
          success = false;
        }
        if (pref_alias.verify().passed())
        {
          success = false;
        }

        NodeT  pmech_speed;
        ModelT speed_alias(makeData());
        speed_alias.getPorts().out.template get<SignalOutputs::pmech>().connect(&pmech_speed);
        speed_alias.getPorts().in.template get<SignalInputs::speed>().connect(&pmech_speed);
        if (speed_alias.allocate() != 0)
        {
          success = false;
        }
        if (speed_alias.verify().passed())
        {
          success = false;
        }

        ScalarT shared_value{ZERO<RealT>};
        IdxT    shared_index{static_cast<IdxT>(99)};
        NodeT   shared_input;
        NodeT   pmech;
        shared_input.link(&shared_value, &shared_index);

        ModelT input_alias(makeData());
        input_alias.getPorts().out.template get<SignalOutputs::pmech>().connect(&pmech);
        input_alias.getPorts().in.template get<SignalInputs::speed>().connect(&shared_input);
        input_alias.getPorts().in.template get<SignalInputs::pref>().connect(&shared_input);
        if (input_alias.allocate() != 0)
        {
          success = false;
        }
        if (input_alias.verify().passed())
        {
          success = false;
        }

        return success;
      }

      template <typename VectorT>
      std::vector<RealT> copyVector(const VectorT& vector) const
      {
        const auto* values = vector.getData();
        return std::vector<RealT>(values,
                                  values + static_cast<size_t>(vector.getSize()));
      }

      /// Every row of a vector still holds its snapshot value.
      template <typename VectorT>
      bool vectorUnchanged(const VectorT&            vector,
                           const std::vector<RealT>& snapshot,
                           const char*               what) const
      {
        bool        success = true;
        const auto* values  = vector.getData();
        for (size_t i = 0; i < snapshot.size(); ++i)
        {
          const RealT value = static_cast<RealT>(values[i]);
          if (!preserved(value, snapshot[i])
              && !rowMatches(value, snapshot[i], what, i, "changed"))
          {
            success = false;
          }
        }
        return success;
      }

      template <typename T>
      void setState(PhasorDynamics::Governor::GastPti<T, IdxT>& gastpti,
                    std::initializer_list<VariableValue>        values) const
      {
        auto* y = gastpti.y().getData();
        for (const auto& [variable, value] : values)
        {
          y[index(variable)] = static_cast<T>(value);
        }
        gastpti.y().setDataUpdated();
      }

      /// setState() for the derivative vector.
      template <typename T>
      void setDerivative(PhasorDynamics::Governor::GastPti<T, IdxT>& gastpti,
                         std::initializer_list<VariableValue>        values) const
      {
        auto* yp = gastpti.yp().getData();
        for (const auto& [variable, value] : values)
        {
          yp[index(variable)] = static_cast<T>(value);
        }
        gastpti.yp().setDataUpdated();
      }

      /// Compare one vector row against its expected value. Every row check
      /// in this suite reports through here, so failures share one format.
      /// Variables are named by the canonical enum used by the expectation.
      static bool rowMatches(RealT       actual,
                             RealT       expected,
                             const char* what,
                             size_t      row,
                             const char* context)
      {
        if (isEqual(actual, expected, kTol))
        {
          return true;
        }
        std::cout << "GASTPTI " << what << " row " << row << ' ' << context
                  << " mismatch: "
                  << std::setprecision(std::numeric_limits<RealT>::max_digits10) << actual
                  << " != " << expected << '\n';
        return false;
      }

      /// Check selected rows of a model vector against expected values.
      template <typename VectorT, typename ValuesT>
      bool rowsMatch(const VectorT& vector,
                     const ValuesT& values,
                     const char*    what,
                     const char*    context) const
      {
        bool        success       = true;
        const auto* vector_values = vector.getData();
        for (const auto& [variable, expected] : values)
        {
          const size_t row = index(variable);
          if (!rowMatches(static_cast<RealT>(vector_values[row]), expected, what, row, context))
          {
            success = false;
          }
        }
        return success;
      }

      bool residualsMatch(const GastPtiT&                      gastpti,
                          std::initializer_list<VariableValue> values,
                          const char*                          context = "") const
      {
        return rowsMatch(gastpti.getResidual(), values, "residual", context);
      }

      template <size_t size>
      bool residualsMatch(const GastPtiT&                        gastpti,
                          const std::array<VariableValue, size>& values,
                          const char*                            context = "") const
      {
        return rowsMatch(gastpti.getResidual(), values, "residual", context);
      }

      bool stateMatches(const GastPtiT&                      gastpti,
                        std::initializer_list<VariableValue> values,
                        const char*                          context = "") const
      {
        return rowsMatch(gastpti.y(), values, "state", context);
      }

      template <size_t size>
      bool stateMatches(const GastPtiT&                        gastpti,
                        const std::array<VariableValue, size>& values,
                        const char*                            context = "") const
      {
        return rowsMatch(gastpti.y(), values, "state", context);
      }

      /// The model sits at a steady state: every residual and every
      /// derivative is zero.
      bool allResidualsZero(const GastPtiT& gastpti) const
      {
        bool        success = true;
        const auto* f       = gastpti.getResidual().getData();
        const auto* yp      = gastpti.yp().getData();
        for (size_t row = 0; row < static_cast<size_t>(gastpti.getResidual().getSize()); ++row)
        {
          if (!rowMatches(static_cast<RealT>(f[row]), 0.0, "residual", row, "at rest"))
          {
            success = false;
          }
          if (!rowMatches(static_cast<RealT>(yp[row]), 0.0, "derivative", row, "at rest"))
          {
            success = false;
          }
        }
        return success;
      }

      bool scalarMatches(ScalarT     actual,
                         ScalarT     expected,
                         const char* label,
                         ScalarT     tolerance = kTol) const
      {
        if (isEqual(actual, expected, tolerance))
        {
          return true;
        }
        std::cout << label << " mismatch: "
                  << std::setprecision(std::numeric_limits<RealT>::max_digits10) << actual
                  << " != " << expected << "\n";
        return false;
      }

      /// A value retains exactly what its owner supplied, including signed
      /// infinities and NaN.
      static bool preserved(RealT actual, RealT expected)
      {
        if (std::isnan(expected))
        {
          return std::isnan(actual);
        }
        return actual == expected;
      }

      bool scalarPreserved(ScalarT actual, ScalarT expected, const char* label) const
      {
        const RealT actual_value   = static_cast<RealT>(actual);
        const RealT expected_value = static_cast<RealT>(expected);
        if (preserved(actual_value, expected_value))
        {
          return true;
        }
        std::cout << label << " changed: "
                  << std::setprecision(std::numeric_limits<RealT>::max_digits10)
                  << actual_value << " != " << expected_value << '\n';
        return false;
      }

      bool jacobianRowMatches(
          const DependencyTracking::Variable::DependencyMap& actual,
          const DependencyTracking::Variable::DependencyMap& expected,
          size_t                                             row,
          const char*                                        context,
          RealT                                              tolerance = kTol) const
      {
        if (isEqual(actual, expected, tolerance))
        {
          return true;
        }

        std::cout << "GASTPTI Jacobian row " << row << ' ' << context
                  << " mismatch\n";
        return false;
      }

      bool jacobianMatches(
          const std::vector<DependencyTracking::Variable::DependencyMap>& actual,
          const std::vector<DependencyTracking::Variable::DependencyMap>& expected,
          const char*                                                     context,
          RealT                                                           tolerance = kTol) const
      {
        if (actual.size() != expected.size())
        {
          std::cout << "GASTPTI Jacobian " << context << " row-count mismatch: "
                    << actual.size() << " != " << expected.size() << '\n';
          return false;
        }

        bool success = true;
        for (size_t row = 0; row < actual.size(); ++row)
        {
          if (!jacobianRowMatches(actual[row], expected[row], row, context, tolerance))
          {
            success = false;
          }
        }
        return success;
      }

      /// @todo Remove and setup the test to not rely on explicit variable numbering
      void numberVariables(Fixture<DependencyTracking::Variable>& fixture) const
      {
        auto* y  = fixture.gastpti.y().getData();
        auto* yp = fixture.gastpti.yp().getData();

        const auto model_size = static_cast<size_t>(fixture.gastpti.size());
        for (size_t i = 0; i < model_size; ++i)
        {
          y[i].setVariableNumber(2 * i);
          yp[i].setVariableNumber(2 * i + 1);
        }
        for (auto variant : Utilities::enum_values<External>())
        {
          const auto port = static_cast<size_t>(variant);
          fixture.input(port).setVariableNumber(2 * fixture.inputIndex(port));
        }

        fixture.gastpti.y().setDataUpdated();
        fixture.gastpti.yp().setDataUpdated();
      }

      std::vector<DependencyTracking::Variable::DependencyMap> dependencyTrackingJacobian(
          const Data&                          data,
          RealT                                pmech,
          TestStatus&                          success,
          std::initializer_list<VariableValue> overrides) const
      {
        using DepVar = DependencyTracking::Variable;

        Fixture<DepVar> fixture(withInitialValues(data, pmech, pmech));
        fixture.attachAllInputs();
        success *= fixture.initialize();
        setAnswerKeyInputs(fixture);
        setAnswerKeyState(fixture.gastpti);
        setState(fixture.gastpti, overrides);
        numberVariables(fixture);
        fixture.gastpti.updateTime(0.0, 1.0);
        success *= (fixture.evaluate() == 0);
        success *= (fixture.gastpti.evaluateJacobian() == 0);

        return MapFromCsr(fixture.gastpti.getCsrJacobian());
      }

#ifdef GRIDKIT_ENABLE_ENZYME
      std::vector<DependencyTracking::Variable::DependencyMap> enzymeJacobian(
          const Data&                          data,
          RealT                                pmech,
          TestStatus&                          success,
          std::initializer_list<VariableValue> overrides) const
      {
        Fixture<ScalarT> fixture(withInitialValues(data, pmech, pmech));
        fixture.attachAllInputs();
        success *= fixture.initialize();
        setAnswerKeyInputs(fixture);
        setAnswerKeyState(fixture.gastpti);
        setState(fixture.gastpti, overrides);
        fixture.gastpti.updateTime(0.0, 1.0);
        success *= (fixture.evaluate() == 0);
        success *= (fixture.gastpti.setSignalIndices() == 0);
        success *= (fixture.gastpti.evaluateJacobian() == 0);
        success *= (fixture.gastpti.constructCsr() == 0);

        return MapFromCsr(fixture.gastpti.getCsrJacobian());
      }

#endif
    };
  } // namespace Testing
} // namespace GridKit
