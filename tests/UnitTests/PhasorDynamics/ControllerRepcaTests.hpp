#pragma once

#include <array>
#include <initializer_list>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <string_view>
#include <utility>
#include <variant>
#include <vector>

#include <GridKit/AutomaticDifferentiation/DependencyTracking/Variable.hpp>
#include <GridKit/Definitions.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/Bus.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REPCA/Repca.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REPCA/RepcaData.hpp>
#include <GridKit/Model/Signals/SignalConnector/SignalConnector.hpp>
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
    class ControllerRepcaTests
    {
    public:
      using ScalarT = scalar_type;
      using IdxT    = index_type;
      using RealT   = typename PhasorDynamics::Component<ScalarT, IdxT>::RealT;

      ControllerRepcaTests()  = default;
      ~ControllerRepcaTests() = default;

      static constexpr RealT kTol =
          static_cast<RealT>(100.0) * std::numeric_limits<RealT>::epsilon();

      /// The error of a rest state, divided by the smallest time constant.
      static constexpr RealT kRestTol = static_cast<RealT>(1.0e-12);

      /// Validate construction, defaults, parameters, signals, and time floors.
      TestOutcome validation()
      {
        TestStatus success = true;

        const auto previous_verbosity = Log::verbosity();
        // Suppress expected errors and warnings from the invalid cases below.
        // Use EVERYTHING to inspect those diagnostics.
        Log::setVerbosity(Log::Verbosity::NONE);

        PhasorDynamics::Bus<ScalarT, IdxT> bus(1.0, 0.0);

        PhasorDynamics::Controller::Repca<ScalarT, IdxT> empty(Data{});
        empty.getBusPorts().template get<GridKit::PhasorDynamics::Controller::RepcaBuses::bus>().connect(&bus);
        success *= (empty.size() == static_cast<IdxT>(Utilities::enum_size<Vars>()));
        success *= (!empty.verify().passed());

        Fixture<ScalarT> configured(makeData());
        configured.attachAllInputs();
        success *= (configured.repca.size() == static_cast<IdxT>(Utilities::enum_size<Vars>()));
        success *= (configured.repca.getMonitor() != nullptr);
        success *= (configured.repca.verify().passed());

        Fixture<ScalarT> documented_defaults(makeMinimalData());
        documented_defaults.attachAllInputs();
        success *= (documented_defaults.repca.verify().passed());
        success *= defaultsMatchDocumentedValues();

        auto zero_gains_data                    = makeData();
        zero_gains_data.parameters[Params::Kp]  = 0.0;
        zero_gains_data.parameters[Params::Kpg] = 0.0;
        Fixture<ScalarT> zero_gains(zero_gains_data);
        zero_gains.attachAllInputs();
        success *= (zero_gains.repca.verify().passed());

        auto integer_numeric                    = makeData();
        integer_numeric.parameters[Params::mva] = static_cast<IdxT>(100);
        Fixture<ScalarT> integer_parameter(integer_numeric);
        integer_parameter.attachAllInputs();
        success *= (integer_parameter.repca.verify().passed());

        PhasorDynamics::Controller::Repca<ScalarT, IdxT> missing_signals(makeData());
        missing_signals.getBusPorts().template get<GridKit::PhasorDynamics::Controller::RepcaBuses::bus>().connect(&bus);
        success *= (!missing_signals.verify().passed());

        success *= invalidParameterCase(Params::mva, 0.0);
        success *= invalidParameterCase(Params::Tfv, -0.1);
        success *= invalidParameterCase(Params::Kp, -0.1);
        success *= invalidParameterCase(Params::Kpg, -0.1);
        success *= invalidParameterCase(Params::dbdlow, 0.1);
        success *= invalidParameterCase(Params::dbdupper, -0.1);
        success *= invalidParameterCase(Params::emin, 0.1);
        success *= invalidParameterCase(Params::emax, -0.1);
        success *= invalidParameterCase(Params::Qmin, 1.1);
        success *= invalidParameterCase(Params::fdbd1, 0.1);
        success *= invalidParameterCase(Params::fdbd2, -0.1);
        success *= invalidParameterCase(Params::Ddn, -0.1);
        success *= invalidParameterCase(Params::Dup, -0.1);
        success *= invalidParameterCase(Params::femin, 0.1);
        success *= invalidParameterCase(Params::femax, -0.1);
        success *= invalidParameterCase(Params::Pmin, 2.1);
        success *= invalidParameterCase(Params::mva, true);

        success *= invalidParameterCase(Params::Tfltr, -0.2);
        success *= invalidParameterCase(Params::Tft, -0.1);
        success *= invalidParameterCase(Params::Tp, -0.3);
        success *= invalidParameterCase(Params::Tlag, -0.4);

        const RealT                  nan      = std::numeric_limits<RealT>::quiet_NaN();
        const RealT                  infinity = std::numeric_limits<RealT>::infinity();
        const std::array<Params, 28> real_parameters{{
            Params::mva,
            Params::Tfltr,
            Params::Vfrz,
            Params::Rc,
            Params::Xc,
            Params::Kc,
            Params::dbdlow,
            Params::dbdupper,
            Params::emax,
            Params::emin,
            Params::Kp,
            Params::Ki,
            Params::Qmax,
            Params::Qmin,
            Params::Tft,
            Params::Tfv,
            Params::Tp,
            Params::fdbd1,
            Params::fdbd2,
            Params::Ddn,
            Params::Dup,
            Params::femax,
            Params::femin,
            Params::Kpg,
            Params::Kig,
            Params::Pmax,
            Params::Pmin,
            Params::Tlag,
        }};
        for (const Params parameter : real_parameters)
        {
          success *= invalidParameterCase(parameter, nan);
          success *= invalidParameterCase(parameter, infinity);
          success *= invalidParameterCase(parameter, -infinity);
        }
        success *= invalidParameterCase(Params::mva, std::numeric_limits<RealT>::max());

        {
          Fixture<ScalarT> nonfinite_system_base(makeData(), 1.0, 0.0, infinity);
          nonfinite_system_base.attachAllInputs();
          success *= (!nonfinite_system_base.repca.verify().passed());
        }
        {
          auto tiny_base_data                    = makeData();
          tiny_base_data.parameters[Params::mva] = std::numeric_limits<RealT>::min();
          Fixture<ScalarT> overflowing_base_ratio(tiny_base_data,
                                                  1.0,
                                                  0.0,
                                                  std::numeric_limits<RealT>::max());
          overflowing_base_ratio.attachAllInputs();
          success *= (!overflowing_base_ratio.repca.verify().passed());
        }

        const std::array<Params, 3> flag_parameters{{
            Params::VcompFlag,
            Params::RefFlag,
            Params::Freqflag,
        }};
        const std::array<bool, 2>   valid_flag_values{{false, true}};
        const std::array<IdxT, 3>   invalid_integral_flag_values{{
            static_cast<IdxT>(0),
            static_cast<IdxT>(1),
            static_cast<IdxT>(2),
        }};
        const std::array<RealT, 5>  invalid_real_flag_values{{
            static_cast<RealT>(0.0),
            static_cast<RealT>(0.5),
            static_cast<RealT>(1.0),
            nan,
            infinity,
        }};
        for (const Params flag : flag_parameters)
        {
          for (const bool value : valid_flag_values)
          {
            auto data             = makeData();
            data.parameters[flag] = value;
            Fixture<ScalarT> model(data);
            model.attachAllInputs();
            success *= (model.repca.verify().passed());
          }

          for (const IdxT value : invalid_integral_flag_values)
          {
            success *= invalidParameterCase(flag, value);
          }

          for (const RealT value : invalid_real_flag_values)
          {
            success *= invalidParameterCase(flag, value);
          }
        }

        PhasorDynamics::Controller::Repca<ScalarT, IdxT> busless(makeData());
        success *= (!busless.verify().passed());

        success *= unlinkedSignalRejected<Ext::ir>();
        success *= unlinkedSignalRejected<Ext::ii>();
        success *= unlinkedSignalRejected<Ext::p>();
        success *= unlinkedSignalRejected<Ext::q>();
        success *= unlinkedSignalRejected<Ext::freq>();
        success *= unlinkedSignalRejected<Ext::vref>();
        success *= unlinkedSignalRejected<Ext::pref>();
        success *= unlinkedSignalRejected<Ext::qref>();
        success *= unlinkedSignalRejected<Ext::freqref>();

        auto floor_data                      = makeInitializationData();
        floor_data.parameters[Params::Tfltr] = 0.0;
        floor_data.parameters[Params::Tfv]   = 0.0;
        floor_data.parameters[Params::Tp]    = 0.0;
        floor_data.parameters[Params::Tlag]  = 0.0;

        Fixture<ScalarT> floored(floor_data, 0.8, 0.6);
        floored.attachAllInputs();
        success *= floored.initialize();
        success *= (floored.repca.evaluateResidual() == 0);
        success *= allResidualsWithinInitTolerance(floored.repca);

        auto* y                = floored.repca.y().getData();
        y[index(Vars::VMEAS)] -= 0.001;
        y[index(Vars::QMEAS)] -= 0.002;
        y[index(Vars::PMEAS)] -= 0.003;
        y[index(Vars::PREF)]  -= 0.004;
        floored.repca.y().setDataUpdated();
        floored.repca.gather();
        success *= (floored.repca.evaluateResidual() == 0);
        const std::array<VariableValue, 4> floored_residuals{{
            {Vars::VMEAS, 1.0},
            {Vars::QMEAS, 2.0},
            {Vars::PMEAS, 3.0},
            {Vars::PREF, 4.0},
        }};
        success *= residualsMatch(floored.repca,
                                  floored_residuals,
                                  "floored time constants");

        Log::setVerbosity(previous_verbosity);
        return success.report(__func__);
      }

      /// Check initialization state, given references, monitors, and flag modes.
      TestOutcome initializationAndSignals()
      {
        TestStatus success = true;

        Fixture<ScalarT> fixture(makeInitializationData(), 0.8, 0.6);
        fixture.attachAllInputs();
        success *= fixture.initialize();
        success *= (fixture.repca.tagDifferentiable() == 0);
        fixture.repca.gather();
        success *= (fixture.repca.evaluateResidual() == 0);

        const std::array<VariableValue, Utilities::enum_size<Vars>()> initial_state{{
            {Vars::VMEAS, 0.984002032518226},
            {Vars::QMEAS, 0.2},
            {Vars::XQPI, 0.5},
            {Vars::XQLAG, 0.5},
            {Vars::PMEAS, 0.8},
            {Vars::XPPI, 0.9},
            {Vars::PREF, 0.9},
            {Vars::V, 1.0},
            {Vars::VLDC, 0.984002032518226},
            {Vars::VDROOP, 1.08},
            {Vars::VCTRL, 0.984002032518226},
            {Vars::SFRZ, 1.0},
            {Vars::ERQ, 0.0},
            {Vars::ERQDB, 0.0},
            {Vars::ERQLIM, 0.0},
            {Vars::QPI, 0.5},
            {Vars::EF, 0.0},
            {Vars::EP, 0.0},
            {Vars::EPLIM, 0.0},
            {Vars::PPI, 0.9},
        }};
        success *= stateMatches(fixture.repca, initial_state, "initialization");

        success *= scalarPreserved(fixture.input(Ext::ir), 0.2, "preserved ir");
        success *= scalarPreserved(fixture.input(Ext::ii), -0.1, "preserved ii");
        success *= scalarPreserved(fixture.input(Ext::p), 0.4, "preserved p");
        success *= scalarPreserved(fixture.input(Ext::q), 0.1, "preserved q");
        success *= scalarPreserved(fixture.input(Ext::freq), 0.99, "preserved freq");
        success *= scalarPreserved(fixture.qext(), 0.25, "given qext");
        success *= scalarPreserved(fixture.pext(), 0.45, "preserved pext");
        success *= scalarMatches(fixture.input(Ext::vref), 0.984002032518226, "preserved vref");
        success *= scalarMatches(fixture.input(Ext::pref), 0.4, "preserved pref");
        success *= scalarMatches(fixture.input(Ext::qref), 0.1, "preserved qref");
        success *= scalarMatches(fixture.input(Ext::freqref), 0.99, "preserved freqref");

        for (size_t row = 0; row < Utilities::enum_size<Vars>(); ++row)
        {
          const bool expected = row <= index(Vars::PREF);
          if (fixture.repca.tag()[row] != expected)
          {
            std::cout << "REPCA differentiability tag " << row << " mismatch\n";
            success = false;
          }
        }

        constexpr RealT absolute_tolerance = 2.5e-7;

        success *= (fixture.repca.setAbsoluteTolerance(absolute_tolerance) == 0);

        const auto* tolerances = fixture.repca.absoluteTolerance().getData();
        for (size_t row = 0; row < Utilities::enum_size<Vars>(); ++row)
        {
          success *= valueUnchanged(tolerances[row],
                                    absolute_tolerance,
                                    "absolute tolerance",
                                    row);
        }

        const std::array<RealT, 5> initial_monitors{{
            0.25,
            0.45,
            0.984002032518226,
            0.2,
            0.8,
        }};
        success *= monitorMatches(fixture.repca, initial_monitors, "initialization");

        success *= allResidualsWithinInitTolerance(fixture.repca);

        {
          auto exact_data                        = makeInitializationData();
          exact_data.parameters[Params::mva]     = 73.0;
          exact_data.parameters[Params::RefFlag] = false;

          // This non-binary base ratio exposes any component-base round trip.
          Fixture<ScalarT> exact_commands(exact_data, 0.8, 0.6);
          exact_commands.attachAllInputs();
          success *= exact_commands.initialize();
          success *= scalarPreserved(exact_commands.qext(), 0.25, "qext signal");
          success *= scalarPreserved(exact_commands.pext(), 0.45, "pext signal");
          success *= scalarPreserved(exact_commands.input(Ext::qref), 0.1, "qref signal");
          exact_commands.repca.gather();
          success *= (exact_commands.repca.evaluateResidual() == 0);
          success *= allResidualsWithinInitTolerance(exact_commands.repca);
        }

        // An unattached frequency is nominal.
        auto fallback_data                                  = makeInitializationData();
        fallback_data.initial_values[InitialValue::freqref] = 1.0;
        fallback_data.initial_values.erase(InitialValue::freq);
        Fixture<ScalarT> fallback(fallback_data, 0.8, 0.6);
        fallback.attachAllInputs(false);
        const auto previous_verbosity = Log::verbosity();
        // Suppress the expected missing-frequency warning for this fallback case.
        // Use EVERYTHING to inspect the diagnostic.
        Log::setVerbosity(Log::Verbosity::NONE);
        success *= fallback.initialize();
        Log::setVerbosity(previous_verbosity);
        success *= scalarMatches(fallback.input(Ext::freqref), 1.0, "default frequency");
        fallback.repca.gather();
        success *= (fallback.repca.evaluateResidual() == 0);
        success *= allResidualsWithinInitTolerance(fallback.repca);

        Fixture<ScalarT> outputless(makeInitializationData(),
                                    0.8,
                                    0.6,
                                    100.0e6,
                                    false);
        outputless.attachAllInputs();
        success *= outputless.initialize();
        success *= (outputless.repca.evaluateResidual() == 0);
        success *= scalarMatches(outputless.qext(), 0.25, "unassigned qext");
        success *= scalarMatches(outputless.pext(), 0.45, "unassigned pext");
        success *= monitorMatches(outputless.repca,
                                  initial_monitors,
                                  "unassigned command outputs");
        success *= allResidualsWithinInitTolerance(outputless.repca);

        struct FlagCase
        {
          const char* label;
          bool        voltage_compensation;
          bool        voltage_reference;
          bool        frequency_control;
          RealT       voltage;
          RealT       pref;
          RealT       pext;
        };

        const std::array<FlagCase, 8> flag_cases{{
            {"droop/reactive-reference/disabled-frequency", false, false, false, 1.08, 0.8, 0.0},
            {"droop/reactive-reference/enabled-frequency", false, false, true, 1.08, 0.9, 0.45},
            {"droop/voltage-reference/disabled-frequency", false, true, false, 1.08, 0.8, 0.0},
            {"droop/voltage-reference/enabled-frequency", false, true, true, 1.08, 0.9, 0.45},
            {"line-drop/reactive-reference/disabled-frequency", true, false, false, 0.984002032518226, 0.8, 0.0},
            {"line-drop/reactive-reference/enabled-frequency", true, false, true, 0.984002032518226, 0.9, 0.45},
            {"line-drop/voltage-reference/disabled-frequency", true, true, false, 0.984002032518226, 0.8, 0.0},
            {"line-drop/voltage-reference/enabled-frequency", true, true, true, 0.984002032518226, 0.9, 0.45},
        }};
        for (const auto& test_case : flag_cases)
        {
          auto data                          = makeInitializationData();
          data.parameters[Params::VcompFlag] = test_case.voltage_compensation;
          data.parameters[Params::RefFlag]   = test_case.voltage_reference;
          data.parameters[Params::Freqflag]  = test_case.frequency_control;

          data.initial_values[InitialValue::vref] = test_case.voltage;

          Fixture<ScalarT> scenario(data, 0.8, 0.6);
          scenario.attachAllInputs();
          success *= scenario.initialize();
          success *= (scenario.repca.evaluateResidual() == 0);

          const std::array<VariableValue, 4> expected_state{{
              {Vars::VMEAS, test_case.voltage},
              {Vars::VCTRL, test_case.voltage},
              {Vars::PREF, test_case.pref},
              {Vars::PPI, test_case.pref},
          }};
          success *= stateMatches(scenario.repca,
                                  expected_state,
                                  test_case.label);
          success *= scalarMatches(scenario.qext(), 0.25, test_case.label);
          success *= scalarMatches(scenario.pext(), test_case.pext, test_case.label);
          success *= allResidualsWithinInitTolerance(scenario.repca);
        }

        return success.report(__func__);
      }

      /// Commands at, on, and beyond the limits, and asymmetric error limits.
      TestOutcome initializationDomain()
      {
        TestStatus success = true;

        const auto data = makeInitializationData();

        auto collapsed_data = data;

        collapsed_data.parameters[Params::Qmin] = 0.5;
        collapsed_data.parameters[Params::Qmax] = 0.5;
        collapsed_data.parameters[Params::Pmin] = 0.9;
        collapsed_data.parameters[Params::Pmax] = 0.9;

        auto reactive_aw_data                         = makeInitializationData();
        reactive_aw_data.parameters[Params::dbdupper] = 0.03;
        reactive_aw_data.parameters[Params::emin]     = 0.0;

        struct ReactiveErrorCase
        {
          const char* label;
          bool        voltage_reference;
          RealT       vr;
          RealT       vi;
          RealT       vref;
        };

        // The reactive error of -0.22 rests at the lower error limit of zero.
        // The reactive reference is -0.01 on the system base.
        const std::array<ReactiveErrorCase, 3> reactive_error_cases{{
            {"reactive-power error at emin", false, 0.8, 0.6, 0.0},
            {"voltage error at emin", true, 0.8, 0.6, 0.764002032518226},
            {"voltage error at emin and low voltage", true, 0.2, 0.0, -0.0338280364823962},
        }};
        for (const auto& test_case : reactive_error_cases)
        {
          auto error_data                               = reactive_aw_data;
          error_data.parameters[Params::RefFlag]        = test_case.voltage_reference;
          error_data.initial_values[InitialValue::vref] = test_case.vref;
          error_data.initial_values[InitialValue::qref] = -0.01;

          Fixture<ScalarT> reactive_error(error_data, test_case.vr, test_case.vi);
          reactive_error.attachAllInputs();
          success *= reactive_error.initialize();
          success *= (reactive_error.repca.evaluateResidual() == 0);
          success *= stateMatches(reactive_error.repca,
                                  {{Vars::ERQDB, -0.2}, {Vars::ERQLIM, 0.0}},
                                  test_case.label);
          success *= allResidualsWithinInitTolerance(reactive_error.repca);
        }

        // Below the freeze voltage a nonzero error is at rest.
        auto frozen_data                     = reactive_aw_data;
        frozen_data.parameters[Params::Vfrz] = 0.9;

        {
          Fixture<ScalarT> frozen_reactive_rate(frozen_data, 0.05, 0.0);
          frozen_reactive_rate.attachAllInputs();
          success *= frozen_reactive_rate.initialize();
          success *= (frozen_reactive_rate.repca.evaluateResidual() == 0);
          success *= allResidualsWithinInitTolerance(frozen_reactive_rate.repca);
        }

        {
          auto active_aw_data                      = makeInitializationData();
          active_aw_data.parameters[Params::fdbd2] = 0.025;
          active_aw_data.parameters[Params::femin] = 0.0;

          active_aw_data.initial_values[InitialValue::freqref] = 0.995;
          active_aw_data.initial_values[InitialValue::pref]    = 0.3;
          Fixture<ScalarT> asymmetric_active(active_aw_data, 0.8, 0.6);
          asymmetric_active.attachAllInputs();
          success *= asymmetric_active.initialize();
          success *= (asymmetric_active.repca.evaluateResidual() == 0);
          const std::array<VariableValue, 3> lower_active_state{{
              {Vars::EF, 0.0},
              {Vars::EP, -0.2},
              {Vars::EPLIM, 0.0},
          }};
          success *= stateMatches(asymmetric_active.repca,
                                  lower_active_state,
                                  "lower active-error boundary");
          success *= allResidualsWithinInitTolerance(asymmetric_active.repca);
        }

        {
          auto active_aw_data                      = makeInitializationData();
          active_aw_data.parameters[Params::fdbd1] = -0.025;
          active_aw_data.parameters[Params::femax] = 0.0;

          active_aw_data.initial_values[InitialValue::freqref] = 0.985;
          active_aw_data.initial_values[InitialValue::pref]    = 0.5;
          Fixture<ScalarT> asymmetric_active(active_aw_data, 0.8, 0.6);
          asymmetric_active.attachAllInputs();
          success *= asymmetric_active.initialize();
          success *= (asymmetric_active.repca.evaluateResidual() == 0);
          const std::array<VariableValue, 3> upper_active_state{{
              {Vars::EF, 0.0},
              {Vars::EP, 0.2},
              {Vars::EPLIM, 0.0},
          }};
          success *= stateMatches(asymmetric_active.repca,
                                  upper_active_state,
                                  "upper active-error boundary");
          success *= allResidualsWithinInitTolerance(asymmetric_active.repca);
        }

        {
          const auto previous_verbosity = Log::verbosity();
          // Suppress the expected error. Use EVERYTHING to inspect it.
          Log::setVerbosity(Log::Verbosity::NONE);

          auto invalid_data                    = data;
          invalid_data.parameters[Params::Ddn] = -0.1;
          Fixture<ScalarT> invalid_fixture(invalid_data);
          invalid_fixture.attachAllInputs();
          success *= (invalid_fixture.repca.allocate() == 0);
          success *= (invalid_fixture.repca.initialize() != 0);

          Log::setVerbosity(previous_verbosity);
        }

        {
          Fixture<ScalarT> collapsed_limits(collapsed_data, 0.8, 0.6);
          collapsed_limits.attachAllInputs();
          success *= collapsed_limits.initialize();
          success *= (collapsed_limits.repca.evaluateResidual() == 0);
          const std::array<VariableValue, 6> collapsed_state{{
              {Vars::XQPI, 0.5},
              {Vars::XQLAG, 0.5},
              {Vars::QPI, 0.5},
              {Vars::XPPI, 0.9},
              {Vars::PREF, 0.9},
              {Vars::PPI, 0.9},
          }};
          success *= stateMatches(collapsed_limits.repca,
                                  collapsed_state,
                                  "collapsed Q/P limits");
          success *= scalarMatches(collapsed_limits.qext(), 0.25, "reactive boundary");
          success *= scalarMatches(collapsed_limits.pext(), 0.45, "active boundary");
          success *= allResidualsWithinInitTolerance(collapsed_limits.repca);
        }

        struct LimitCase
        {
          const char* label;
          RealT       qext;
          RealT       pext;
          Vars        integrator;
          RealT       output;
        };

        // The base ratio doubles each command into the PI output, which is the
        // integrator state at rest, also at and beyond the limits.
        const std::array<LimitCase, 4> limit_cases{{
            {"reactive PI output below Qmin", -0.5, 0.45, Vars::XQPI, -1.0},
            {"reactive PI output at Qmax", 0.75, 0.45, Vars::XQPI, 1.5},
            {"active PI output at Pmin", 0.25, 0.0, Vars::XPPI, 0.0},
            {"active PI output above Pmax", 0.25, 1.1, Vars::XPPI, 2.2},
        }};
        for (const auto& [label, qext, pext, integrator, output] : limit_cases)
        {
          Fixture<ScalarT> fixture(
              withInitialValues(data, {{InitialValue::qext, qext}, {InitialValue::pext, pext}}),
              0.8,
              0.6);
          fixture.attachAllInputs();
          success *= fixture.initialize();
          success *= scalarPreserved(fixture.qext(), qext, label);
          success *= scalarPreserved(fixture.pext(), pext, label);
          success *= stateMatches(fixture.repca, {{integrator, output}}, label);
        }

        // With frequency control disabled the active PI output is the
        // measured power, 0.8 on the component base.
        auto disabled_data                         = data;
        disabled_data.parameters[Params::Freqflag] = false;

        Fixture<ScalarT> disabled_frequency(disabled_data, 0.8, 0.6);
        disabled_frequency.attachAllInputs();
        success *= disabled_frequency.initialize();
        success *= stateMatches(disabled_frequency.repca, {{Vars::XPPI, 0.8}}, "measured power");

        return success.report(__func__);
      }

      /// Check every residual row against an independent numerical answer key.
      /// The expected values are literals, not a second implementation of REPCA.
      TestOutcome residualEquations()
      {
        TestStatus success = true;

        Fixture<ScalarT> fixture(makeResidualData(), kStateVr, kStateVi);
        fixture.attachAllInputs();
        setAnswerKeyInputs(fixture);
        success *= fixture.prepare(0.0, 0.0);
        setAnswerKeyState(fixture.repca);
        fixture.repca.gather();
        success *= (fixture.repca.evaluateResidual() == 0);

        const std::array<VariableValue, Utilities::enum_size<Vars>()> expected_residuals{{
            {Vars::VMEAS, 0.4},
            {Vars::QMEAS, 0.45},
            {Vars::XQPI, -0.225},
            {Vars::XQLAG, 0.46},
            {Vars::PMEAS, 0.5},
            {Vars::XPPI, -69.0 / 170.0},
            {Vars::PREF, 0.4},
            {Vars::V, -1.28},
            {Vars::VLDC, 0.028},
            {Vars::VDROOP, 0.1},
            {Vars::VCTRL, 0.05},
            {Vars::SFRZ, 0.5},
            {Vars::ERQ, -0.63},
            {Vars::ERQDB, 0.75},
            {Vars::ERQLIM, 0.025},
            {Vars::QPI, -0.05},
            {Vars::EF, -0.015},
            {Vars::EP, -0.4},
            {Vars::EPLIM, 1.1},
            {Vars::PPI, 0.1},
        }};

        success              *= (static_cast<size_t>(fixture.repca.getResidual().getSize())
                    == expected_residuals.size());
        const auto* residual  = fixture.repca.getResidual().getData();
        for (size_t row = 0; row < expected_residuals.size(); ++row)
        {
          const auto variable = expected_residuals[row].variable;
          if (index(variable) != row)
          {
            std::cout << "REPCA residual key position " << row << " names row "
                      << variableName(variable) << '\n';
            success = false;
          }
          success *= scalarMatches(residual[index(variable)],
                                   expected_residuals[row].value,
                                   variableName(variable));
        }
        success *= scalarMatches(fixture.qext(), -0.019, "reactive command");
        success *= scalarMatches(fixture.pext(), 0.175, "active command");

        return success.report(__func__);
      }

      /// Check reactive modes, smooth limits, antiwindup, and lead-lag behavior.
      TestOutcome reactiveControl()
      {
        TestStatus success = true;

        struct FlagCase
        {
          const char* label;
          bool        voltage_compensation;
          bool        voltage_reference;
          RealT       vctrl;
          RealT       erq;
        };

        const std::array<FlagCase, 4> flag_cases{{
            {"droop/reactive-reference", false, false, 0.08, 0.30},
            {"droop/voltage-reference", false, true, 0.08, 0.10},
            {"line-drop/reactive-reference", true, false, -0.08, 0.30},
            {"line-drop/voltage-reference", true, true, -0.08, 0.10},
        }};
        for (const auto& test_case : flag_cases)
        {
          auto data                          = makeResidualData();
          data.parameters[Params::VcompFlag] = test_case.voltage_compensation;
          data.parameters[Params::RefFlag]   = test_case.voltage_reference;

          Fixture<ScalarT> fixture(data);
          fixture.attachAllInputs();
          setAnswerKeyInputs(fixture);
          fixture.input(Ext::vref) = 1.05;
          fixture.input(Ext::qref) = 0.20;

          success *= fixture.prepare(0.0, 0.0);
          setState(fixture.repca,
                   {{Vars::VMEAS, 0.95},
                    {Vars::QMEAS, 0.10},
                    {Vars::VLDC, 0.92},
                    {Vars::VDROOP, 1.08},
                    {Vars::VCTRL, 1.0},
                    {Vars::ERQ, 0.0}});
          fixture.repca.gather();
          success *= (fixture.repca.evaluateResidual() == 0);

          const std::array<VariableValue, 2> expected_residuals{{
              {Vars::VCTRL, test_case.vctrl},
              {Vars::ERQ, test_case.erq},
          }};
          success *= residualsMatch(fixture.repca,
                                    expected_residuals,
                                    test_case.label);
        }

        Fixture<ScalarT> fixture(makeResidualData());
        fixture.attachAllInputs();
        setAnswerKeyInputs(fixture);
        success *= fixture.prepare(0.0, 0.0);

        // A voltage of zero must clear the freeze threshold by the same
        // margin the enabled probe clears it, so the threshold is raised.
        {
          auto freeze_data                     = makeResidualData();
          freeze_data.parameters[Params::Vfrz] = 0.8;

          Fixture<ScalarT> freeze(freeze_data);
          freeze.attachAllInputs();
          setAnswerKeyInputs(freeze);
          success *= freeze.prepare(0.0, 0.0);

          const std::array<DrivenCase, 2> freeze_cases{{
              {0.0, 0.0},
              {1.6, 1.0},
          }};
          for (const auto& test_case : freeze_cases)
          {
            setState(freeze.repca, {{Vars::V, test_case.input}, {Vars::SFRZ, 0.0}});
            freeze.repca.gather();
            success *= (freeze.repca.evaluateResidual() == 0);
            success *= residualsMatch(freeze.repca,
                                      {{Vars::SFRZ, test_case.expected}},
                                      "freeze gate");
          }
        }

        // The interior probe sits at the midpoint of the band, where the
        // smooth deadband cancels exactly.
        const std::array<DrivenCase, 3> deadband_cases{{
            {-0.82, -0.8},
            {0.005, 0.0},
            {0.83, 0.8},
        }};
        for (const auto& test_case : deadband_cases)
        {
          setState(fixture.repca, {{Vars::ERQ, test_case.input}, {Vars::ERQDB, 0.0}});
          fixture.repca.gather();
          success *= (fixture.repca.evaluateResidual() == 0);
          success *= residualsMatch(fixture.repca,
                                    {{Vars::ERQDB, test_case.expected}},
                                    "reactive-power deadband");
        }

        const std::array<DrivenCase, 3> error_limit_cases{{
            {-1.5, -0.7},
            {0.05, 0.05},
            {1.6, 0.8},
        }};
        for (const auto& test_case : error_limit_cases)
        {
          setState(fixture.repca, {{Vars::ERQDB, test_case.input}, {Vars::ERQLIM, 0.0}});
          fixture.repca.gather();
          success *= (fixture.repca.evaluateResidual() == 0);
          success *= residualsMatch(fixture.repca,
                                    {{Vars::ERQLIM, test_case.expected}},
                                    "reactive-power error limit");
        }

        const std::array<DrivenCase, 3> command_limit_cases{{
            {-1.6, -0.8},
            {0.05, 0.05},
            {1.7, 0.9},
        }};
        for (const auto& test_case : command_limit_cases)
        {
          setState(fixture.repca,
                   {{Vars::XQPI, test_case.input},
                    {Vars::ERQLIM, 0.0},
                    {Vars::QPI, 0.0}});
          fixture.repca.gather();
          success *= (fixture.repca.evaluateResidual() == 0);
          success *= residualsMatch(fixture.repca,
                                    {{Vars::QPI, test_case.expected}},
                                    "reactive-power command limit");
        }

        // The limited command feeds back to the PI state; a state beyond a
        // limit holds under outward error and returns under restoring error.
        const std::array<AntiWindupCase, 6> antiwindup_cases{{
            {0.35, 0.3, -0.25, 0.9},
            {-0.25, -0.3, 0.35, -0.9},
            {0.9, 0.4, 0.4, 0.75},
            {0.9, 0.4, 1.4, 0.0},
            {0.2, -0.6, 1.4, -1.05},
            {-0.8, -0.4, -1.3, 0.0},
        }};
        for (const auto& test_case : antiwindup_cases)
        {
          setState(fixture.repca,
                   {{Vars::QPI, test_case.output},
                    {Vars::ERQLIM, test_case.error},
                    {Vars::XQPI, test_case.state},
                    {Vars::SFRZ, 1.0}});
          setDerivative(fixture.repca, {{Vars::XQPI, 0.0}});
          fixture.repca.gather();
          success *= (fixture.repca.evaluateResidual() == 0);
          success *= residualsMatch(fixture.repca,
                                    {{Vars::XQPI, test_case.expected}, {Vars::QPI, 0.0}},
                                    "reactive-power antiwindup");
        }

        setState(fixture.repca,
                 {{Vars::XQLAG, 0.14},
                  {Vars::QPI, 0.27}});
        setDerivative(fixture.repca, {{Vars::XQLAG, -0.04}});
        fixture.repca.gather();
        success *= (fixture.repca.evaluateResidual() == 0);
        success *= residualsMatch(fixture.repca, {{Vars::XQLAG, 0.092}}, "reactive-command lead-lag");
        success *= scalarMatches(fixture.qext(), 0.0752, "reactive command");

        // A state beyond the upper limit holds under outward error, so the
        // row depends on the limited command but not on the state.
        {
          Fixture<DependencyTracking::Variable> blocked(makeResidualData());
          blocked.attachAllInputs();
          setAnswerKeyInputs(blocked);
          success *= blocked.prepare(0.0, 0.0);
          setState(blocked.repca,
                   {{Vars::QPI, 0.9}, {Vars::XQPI, 1.4}, {Vars::ERQLIM, 0.4}, {Vars::SFRZ, 1.0}});
          setDerivative(blocked.repca, {{Vars::XQPI, 0.0}});
          numberVariables(blocked);
          blocked.repca.updateTime(0.0, 1.0);
          blocked.repca.gather();
          success *= (blocked.repca.evaluateResidual() == 0);

          const DependencyTracking::Variable::DependencyMap expected{
              {2 * index(Vars::XQPI) + 1, -1.0}, // @todo Remove these
              {2 * index(Vars::SFRZ), 0.0},      // @todo Remove these
              {2 * index(Vars::ERQLIM), 0.0},    // @todo Remove these
              {2 * index(Vars::QPI), 1.5},       // @todo Remove these
              {2 * index(Vars::XQPI), 0.0},      // @todo Remove these
          };

          success *= jacobianRowMatches(
              blocked.repca.getResidual().getData()[index(Vars::XQPI)].getDependencies(),
              expected,
              index(Vars::XQPI),
              "blocked reactive-power antiwindup",
              kTol);
        }

        return success.report(__func__);
      }

      /// Check active-power modes, smooth limits, antiwindup, and command lag.
      TestOutcome activePowerControl()
      {
        TestStatus success = true;

        struct FlagCase
        {
          const char* label;
          bool        frequency_control;
          RealT       pext;
        };

        const std::array<FlagCase, 2> flag_cases{{
            {"disabled frequency control", false, 0.0},
            {"enabled frequency control", true, 0.4},
        }};
        for (const auto& test_case : flag_cases)
        {
          auto data                         = makeResidualData();
          data.parameters[Params::Freqflag] = test_case.frequency_control;
          Fixture<ScalarT> fixture(data);
          fixture.attachAllInputs();
          setAnswerKeyInputs(fixture);
          success *= fixture.prepare(0.0, 0.0);
          setState(fixture.repca, {{Vars::PREF, 0.8}});
          fixture.repca.gather();
          success *= (fixture.repca.evaluateResidual() == 0);
          success *= scalarMatches(fixture.pext(), test_case.pext, test_case.label);
        }

        Fixture<ScalarT> fixture(makeResidualData());
        fixture.attachAllInputs();
        setAnswerKeyInputs(fixture);
        success *= fixture.prepare(0.0, 0.0);

        // The interior probe sits at the midpoint of the band, where the
        // smooth deadband cancels exactly.
        const std::array<DrivenCase, 3> frequency_deadband_cases{{
            {-0.81, -0.8},
            {0.0025, 0.0},
            {0.815, 0.8},
        }};
        for (const auto& test_case : frequency_deadband_cases)
        {
          fixture.input(Ext::freq)    = 1.0;
          fixture.input(Ext::freqref) = 1.0 + test_case.input;
          setState(fixture.repca, {{Vars::EF, 0.0}});
          fixture.repca.gather();
          success *= (fixture.repca.evaluateResidual() == 0);
          success *= residualsMatch(fixture.repca,
                                    {{Vars::EF, test_case.expected}},
                                    "frequency deadband");
        }

        const std::array<DrivenCase, 3> droop_cases{{
            {-0.9, -1.8},
            {0.0, 0.0},
            {0.9, 0.9},
        }};
        fixture.input(Ext::pref) = 0.2;
        for (const auto& test_case : droop_cases)
        {
          setState(fixture.repca,
                   {{Vars::EF, test_case.input},
                    {Vars::EP, 0.0},
                    {Vars::PMEAS, 0.4}});
          fixture.repca.gather();
          success *= (fixture.repca.evaluateResidual() == 0);
          success *= residualsMatch(fixture.repca,
                                    {{Vars::EP, test_case.expected}},
                                    "frequency droop");
        }

        const std::array<DrivenCase, 3> error_limit_cases{{
            {-1.3, -0.5},
            {0.05, 0.05},
            {1.4, 0.6},
        }};
        for (const auto& test_case : error_limit_cases)
        {
          setState(fixture.repca, {{Vars::EP, test_case.input}, {Vars::EPLIM, 0.0}});
          fixture.repca.gather();
          success *= (fixture.repca.evaluateResidual() == 0);
          success *= residualsMatch(fixture.repca,
                                    {{Vars::EPLIM, test_case.expected}},
                                    "active-power error limit");
        }

        const std::array<DrivenCase, 3> command_limit_cases{{
            {-0.8, 0.0},
            {1.0, 1.0},
            {2.8, 2.0},
        }};
        for (const auto& test_case : command_limit_cases)
        {
          setState(fixture.repca,
                   {{Vars::XPPI, test_case.input},
                    {Vars::EPLIM, 0.0},
                    {Vars::PPI, 0.0}});
          fixture.repca.gather();
          success *= (fixture.repca.evaluateResidual() == 0);
          success *= residualsMatch(fixture.repca,
                                    {{Vars::PPI, test_case.expected}},
                                    "active-power command limit");
        }

        // The limited command feeds back to the PI state; a state beyond a
        // limit holds under outward error and returns under restoring error.
        const std::array<AntiWindupCase, 6> antiwindup_cases{{
            {1.45, 0.5, 0.6, 0.9},
            {0.6, -0.5, 1.45, -0.9},
            {2.0, 1.0, 1.15, 0.9},
            {2.0, 0.5, 2.5, 0.0},
            {1.15, -1.0, 2.85, -0.9},
            {0.0, -0.5, -0.5, 0.0},
        }};
        for (const auto& test_case : antiwindup_cases)
        {
          setState(fixture.repca,
                   {{Vars::PPI, test_case.output},
                    {Vars::XPPI, test_case.state},
                    {Vars::EPLIM, test_case.error}});
          setDerivative(fixture.repca, {{Vars::XPPI, 0.0}});
          fixture.repca.gather();
          success *= (fixture.repca.evaluateResidual() == 0);
          success *= residualsMatch(fixture.repca,
                                    {{Vars::XPPI, test_case.expected}, {Vars::PPI, 0.0}},
                                    "active-power antiwindup");
        }

        setState(fixture.repca, {{Vars::PPI, 0.66}, {Vars::PREF, 0.60}});
        setDerivative(fixture.repca, {{Vars::PREF, 0.05}});
        fixture.repca.gather();
        success *= (fixture.repca.evaluateResidual() == 0);
        success *= residualsMatch(fixture.repca,
                                  {{Vars::PREF, 0.07}},
                                  "active-power command lag");

        return success.report(__func__);
      }

      /// Check every differential residual with nonzero explicit derivatives.
      TestOutcome derivatives()
      {
        TestStatus success = true;

        Fixture<ScalarT> fixture(makeResidualData(), kStateVr, kStateVi);
        fixture.attachAllInputs();
        setAnswerKeyInputs(fixture);
        success *= fixture.prepare(0.0, 0.0);
        setAnswerKeyState(fixture.repca);
        setDerivative(fixture.repca,
                      {{Vars::VMEAS, 0.2},
                       {Vars::QMEAS, -0.1},
                       {Vars::XQPI, 0.4},
                       {Vars::XQLAG, -0.3},
                       {Vars::PMEAS, 0.6},
                       {Vars::XPPI, -0.5},
                       {Vars::PREF, 0.8}});
        fixture.repca.gather();
        success *= (fixture.repca.evaluateResidual() == 0);
        const std::array<VariableValue, 7> expected_residuals{{
            {Vars::VMEAS, 0.3},
            {Vars::QMEAS, 0.35},
            {Vars::XQPI, -0.325},
            {Vars::XQLAG, 0.36},
            {Vars::PMEAS, 0.4},
            {Vars::XPPI, -43.0 / 85.0},
            {Vars::PREF, 0.3},
        }};
        success *= residualsMatch(fixture.repca,
                                  expected_residuals,
                                  "explicit derivatives");

        return success.report(__func__);
      }

      /// Check every dependency-tracking Jacobian row against an independent
      /// numerical and structural answer key, with both selector settings and
      /// a non-unit alpha.
      TestOutcome dependencyTracking()
      {
        TestStatus success = true;

        const auto data       = makeResidualData();
        const auto dependency = dependencyTrackingJacobian(data, success);

        success *= jacobianMatches(dependency,
                                   expectedJacobian(),
                                   "dependency tracking",
                                   kTol);

        auto all_flags_off_data                          = data;
        all_flags_off_data.parameters[Params::VcompFlag] = false;
        all_flags_off_data.parameters[Params::RefFlag]   = false;
        all_flags_off_data.parameters[Params::Freqflag]  = false;
        const auto all_flags_off =
            dependencyTrackingJacobian(all_flags_off_data, success);
        success *= jacobianMatches(all_flags_off,
                                   expectedJacobianAllFlagsOff(),
                                   "all-flags-off dependency tracking",
                                   kTol);

        const auto nonunit_alpha_dependency =
            dependencyTrackingJacobian(data, success, kNonunitAlpha);
        success *= jacobianMatches(nonunit_alpha_dependency,
                                   expectedJacobianNonunitAlpha(),
                                   "non-unit-alpha dependency tracking",
                                   kTol);

        return success.report(__func__);
      }

#ifdef GRIDKIT_ENABLE_ENZYME
      /// One rich state, both selector settings, and a non-unit alpha drive both
      /// sensitivity paths; every Enzyme CSR row must match dependency tracking.
      TestOutcome jacobian()
      {
        TestStatus success = true;

        const auto data = makeResidualData();

        success *= jacobianMatches(enzymeJacobian(data, success),
                                   dependencyTrackingJacobian(data, success),
                                   "Enzyme versus dependency tracking",
                                   kTol);

        auto all_flags_off_data                           = data;
        all_flags_off_data.parameters[Params::VcompFlag]  = false;
        all_flags_off_data.parameters[Params::RefFlag]    = false;
        all_flags_off_data.parameters[Params::Freqflag]   = false;
        success                                          *= jacobianMatches(
            enzymeJacobian(all_flags_off_data, success),
            dependencyTrackingJacobian(all_flags_off_data, success),
            "all-flags-off Enzyme versus dependency tracking",
            kTol);

        success *= jacobianMatches(
            enzymeJacobian(data, success, kNonunitAlpha),
            dependencyTrackingJacobian(data, success, kNonunitAlpha),
            "non-unit-alpha Enzyme versus dependency tracking",
            kTol);

        return success.report(__func__);
      }
#endif

    private:
      using Params       = PhasorDynamics::Controller::RepcaParameters;
      using Vars         = PhasorDynamics::Controller::RepcaInternalVariables;
      using Terms        = PhasorDynamics::Controller::RepcaCouplingTerms;
      using Mon          = PhasorDynamics::Controller::RepcaMonitorableVariables;
      using Data         = PhasorDynamics::Controller::RepcaData<RealT, IdxT>;
      using Ext          = typename Data::SignalInputs;
      using RepcaT       = PhasorDynamics::Controller::Repca<ScalarT, IdxT>;
      using InitialValue = typename Data::InitialValues;

      static constexpr size_t index(Vars variable)
      {
        return static_cast<size_t>(variable);
      }

      static constexpr size_t index(Ext variable)
      {
        return static_cast<size_t>(variable);
      }

      struct VariableValue
      {
        Vars  variable;
        RealT value;
      };

      struct DrivenCase
      {
        RealT input;
        RealT expected;
      };

      struct AntiWindupCase
      {
        RealT output;
        RealT error;
        RealT state;
        RealT expected;
      };

      /// Initial value with the name of the signal, zero if the data gives none
      static RealT initialValue(const Data& data, std::string_view signal)
      {
        for (const auto& [name, value] : data.initial_values)
        {
          if (Utilities::enum_name(name) == signal)
          {
            return std::get<RealT>(value);
          }
        }
        return ZERO<RealT>;
      }

      static Data withInitialValues(Data data, std::initializer_list<std::pair<InitialValue, RealT>> values)
      {
        for (const auto& [name, value] : values)
        {
          data.initial_values[name] = value;
        }
        return data;
      }

      /// Owns the regulated bus, REPCA, assigned command nodes, and attached
      /// input nodes. Signal storage precedes the model so every referenced node
      /// outlives REPCA; copying would invalidate the model and node pointers.
      template <typename T>
      class Fixture
      {
      private:
        std::array<T, Utilities::enum_size<Ext>()>                                 input_values_{};
        std::array<IdxT, Utilities::enum_size<Ext>()>                              input_indices_{};
        std::array<Signals::SignalConnector<T, IdxT>, Utilities::enum_size<Ext>()> input_nodes_{};

        Signals::SignalConnector<T, IdxT> qext_node_;
        Signals::SignalConnector<T, IdxT> pext_node_;
        Data                              data_;

      public:
        explicit Fixture(const Data& data,
                         RealT       vr                     = 1.0,
                         RealT       vi                     = 0.0,
                         RealT       system_va_base         = 100.0e6,
                         bool        assign_command_outputs = true)
          : data_(data),
            bus(static_cast<T>(vr), static_cast<T>(vi)),
            repca(data)
        {
          repca.getBusPorts().template get<Data::Buses::bus>().connect(&bus);
          repca.setSystemBase(60.0, system_va_base);
          if (assign_command_outputs)
          {
            repca.getPorts().out.template get<Data::SignalOutputs::qext>().connect(&qext_node_);
            repca.getPorts().out.template get<Data::SignalOutputs::pext>().connect(&pext_node_);
          }
        }

        Fixture(const Fixture&)            = delete;
        Fixture& operator=(const Fixture&) = delete;

        void attachRequiredInputs()
        {
          const IdxT external_index_base = repca.size() + bus.size();
          for (auto variant : Utilities::enum_values<Ext>())
          {
            const auto port      = static_cast<size_t>(variant);
            input_indices_[port] = external_index_base + static_cast<IdxT>(port);
            input_nodes_[port].link(&input_values_[port], &input_indices_[port]);
          }

          repca.getPorts().in.template get<Data::SignalInputs::ir>().connect(&input_nodes_[index(Ext::ir)]);
          repca.getPorts().in.template get<Data::SignalInputs::ii>().connect(&input_nodes_[index(Ext::ii)]);
          repca.getPorts().in.template get<Data::SignalInputs::p>().connect(&input_nodes_[index(Ext::p)]);
          repca.getPorts().in.template get<Data::SignalInputs::q>().connect(&input_nodes_[index(Ext::q)]);
        }

        void attachAllInputs(bool attach_frequency = true)
        {
          attachRequiredInputs();

          if (attach_frequency)
          {
            repca.getPorts().in.template get<Data::SignalInputs::freq>().connect(&input_nodes_[index(Ext::freq)]);
          }
          repca.getPorts().in.template get<Data::SignalInputs::vref>().connect(&input_nodes_[index(Ext::vref)]);
          repca.getPorts().in.template get<Data::SignalInputs::pref>().connect(&input_nodes_[index(Ext::pref)]);
          repca.getPorts().in.template get<Data::SignalInputs::qref>().connect(&input_nodes_[index(Ext::qref)]);
          repca.getPorts().in.template get<Data::SignalInputs::freqref>().connect(&input_nodes_[index(Ext::freqref)]);
        }

        void setCommands(RealT qext, RealT pext)
        {
          auto* h                             = repca.getCouplingResidual().getData();
          h[static_cast<size_t>(Terms::QEXT)] = static_cast<T>(qext);
          h[static_cast<size_t>(Terms::PEXT)] = static_cast<T>(pext);
          repca.getCouplingResidual().setDataUpdated();
        }

        /// Arrange the allocation, verification, and bus prerequisites.
        bool allocate()
        {
          const bool ready = (bus.allocate() == 0) && (repca.allocate() == 0)
                             && (repca.verify().passed()) && (bus.initialize() == 0);
          if (!ready)
          {
            std::cout << "REPCA fixture preparation failed\n";
          }
          return ready;
        }

        /// Set the commands without initializing the model.
        bool prepare(RealT qext, RealT pext)
        {
          if (!allocate())
          {
            return false;
          }
          setCommands(qext, pext);
          return true;
        }

        /// Initialize from the given values, which the attached inputs agree with.
        bool initialize()
        {
          if (!allocate())
          {
            return false;
          }
          for (auto variant : Utilities::enum_values<Ext>())
          {
            input_values_[index(variant)] = static_cast<T>(initialValue(data_, Utilities::enum_name(variant)));
          }
          if (repca.initialize() != 0)
          {
            std::cout << "REPCA initialization failed\n";
            return false;
          }
          return true;
        }

        T qext() const
        {
          return repca.getCouplingResidual().getData()[static_cast<size_t>(Terms::QEXT)];
        }

        T pext() const
        {
          return repca.getCouplingResidual().getData()[static_cast<size_t>(Terms::PEXT)];
        }

        T& input(Ext port)
        {
          return input_values_[index(port)];
        }

        IdxT inputIndex(Ext port) const
        {
          return input_indices_[index(port)];
        }

        PhasorDynamics::Bus<T, IdxT>               bus;
        PhasorDynamics::Controller::Repca<T, IdxT> repca;
      };

      static constexpr RealT kStateVr      = 0.9;
      static constexpr RealT kStateVi      = 0.4;
      static constexpr RealT kNonunitAlpha = 2.5;

      static constexpr size_t kBusVrColumn        = Utilities::enum_size<Vars>();
      static constexpr size_t kBusViColumn        = kBusVrColumn + 1;
      static constexpr size_t kExternalColumnBase = kBusViColumn + 1;

      static constexpr size_t externalColumn(size_t port)
      {
        return kExternalColumnBase + port;
      }

      Data makeMinimalData() const
      {
        Data data;
        data.device_class          = "Repca";
        data.disambiguation_string = "repca_test";
        data.monitored_variables.insert(Mon::qext);
        data.monitored_variables.insert(Mon::pext);
        data.monitored_variables.insert(Mon::vmeas);
        data.monitored_variables.insert(Mon::qmeas);
        data.monitored_variables.insert(Mon::pmeas);
        return data;
      }

      Data makeExplicitDefaultData() const
      {
        auto data                          = makeMinimalData();
        data.parameters[Params::mva]       = 100.0;
        data.parameters[Params::VcompFlag] = true;
        data.parameters[Params::RefFlag]   = true;
        data.parameters[Params::Freqflag]  = false;
        data.parameters[Params::Tfltr]     = 0.05;
        data.parameters[Params::Vfrz]      = 0.7;
        data.parameters[Params::Rc]        = 0.0;
        data.parameters[Params::Xc]        = 0.0;
        data.parameters[Params::Kc]        = 1.0;
        data.parameters[Params::dbdlow]    = 0.0;
        data.parameters[Params::dbdupper]  = 0.0;
        data.parameters[Params::emax]      = 1.0;
        data.parameters[Params::emin]      = -1.0;
        data.parameters[Params::Kp]        = 10.0;
        data.parameters[Params::Ki]        = 10.0;
        data.parameters[Params::Qmax]      = 1.0;
        data.parameters[Params::Qmin]      = -1.0;
        data.parameters[Params::Tft]       = 0.0;
        data.parameters[Params::Tfv]       = 3.0;
        data.parameters[Params::Tp]        = 0.0;
        data.parameters[Params::fdbd1]     = 0.0;
        data.parameters[Params::fdbd2]     = 0.0;
        data.parameters[Params::Ddn]       = 20.0;
        data.parameters[Params::Dup]       = 0.0;
        data.parameters[Params::femax]     = 1.0;
        data.parameters[Params::femin]     = -1.0;
        data.parameters[Params::Kpg]       = 10.0;
        data.parameters[Params::Kig]       = 10.0;
        data.parameters[Params::Pmax]      = 2.0;
        data.parameters[Params::Pmin]      = 0.0;
        data.parameters[Params::Tlag]      = 3.0;
        return data;
      }

      Data makeData() const
      {
        auto data                         = makeExplicitDefaultData();
        data.parameters[Params::Freqflag] = true;
        data.parameters[Params::Tp]       = 0.05;
        return data;
      }

      /// Distinct nonzero values for every parameter. The limiter bands are
      /// wide enough, and the lag reciprocals exact enough, for probe states
      /// to clear every smooth transition on an exact decimal.
      Data makeResidualData() const
      {
        auto data                         = makeData();
        data.parameters[Params::mva]      = 50.0;
        data.parameters[Params::Tfltr]    = 0.2;
        data.parameters[Params::Rc]       = 0.02;
        data.parameters[Params::Xc]       = 0.03;
        data.parameters[Params::Kc]       = 0.4;
        data.parameters[Params::dbdlow]   = -0.02;
        data.parameters[Params::dbdupper] = 0.03;
        data.parameters[Params::emax]     = 0.8;
        data.parameters[Params::emin]     = -0.7;
        data.parameters[Params::Kp]       = 2.0;
        data.parameters[Params::Ki]       = 3.0;
        data.parameters[Params::Qmax]     = 0.9;
        data.parameters[Params::Qmin]     = -0.8;
        data.parameters[Params::Tft]      = 0.2;
        data.parameters[Params::Tfv]      = 2.5;
        data.parameters[Params::Tp]       = 0.4;
        data.parameters[Params::fdbd1]    = -0.01;
        data.parameters[Params::fdbd2]    = 0.015;
        data.parameters[Params::Ddn]      = 2.0;
        data.parameters[Params::Dup]      = 1.0;
        data.parameters[Params::femax]    = 0.6;
        data.parameters[Params::femin]    = -0.5;
        data.parameters[Params::Kpg]      = 1.7;
        data.parameters[Params::Kig]      = 1.8;
        data.parameters[Params::Pmax]     = 2.0;
        data.parameters[Params::Tlag]     = 0.5;
        return data;
      }

      /// Both deadbands and both error limits are symmetric and the droop
      /// gains are equal, so an operating point with no error reconstructs
      /// exactly; the commands and the freeze threshold clear their limits.
      Data makeInitializationData() const
      {
        auto data                         = makeResidualData();
        data.parameters[Params::Vfrz]     = 0.2;
        data.parameters[Params::dbdupper] = 0.02;
        data.parameters[Params::emin]     = -0.8;
        data.parameters[Params::Qmax]     = 1.5;
        data.parameters[Params::fdbd1]    = -0.015;
        data.parameters[Params::Dup]      = 2.0;
        data.parameters[Params::femin]    = -0.6;

        // A rest state at a terminal voltage of 0.8 + j0.6.
        return withInitialValues(data,
                                 {{InitialValue::qext, 0.25},
                                  {InitialValue::pext, 0.45},
                                  {InitialValue::ir, 0.2},
                                  {InitialValue::ii, -0.1},
                                  {InitialValue::p, 0.4},
                                  {InitialValue::q, 0.1},
                                  {InitialValue::freq, 0.99},
                                  {InitialValue::vref, 0.984002032518226},
                                  {InitialValue::pref, 0.4},
                                  {InitialValue::qref, 0.1},
                                  {InitialValue::freqref, 0.99}});
      }

      template <typename T>
      void setAnswerKeyInputs(Fixture<T>& fixture) const
      {
        fixture.input(Ext::ir)      = static_cast<T>(1.0);
        fixture.input(Ext::ii)      = static_cast<T>(2.0);
        fixture.input(Ext::p)       = static_cast<T>(0.35);
        fixture.input(Ext::q)       = static_cast<T>(0.25);
        fixture.input(Ext::freq)    = static_cast<T>(0.2);
        fixture.input(Ext::vref)    = static_cast<T>(1.05);
        fixture.input(Ext::pref)    = static_cast<T>(0.55);
        fixture.input(Ext::qref)    = static_cast<T>(0.3);
        fixture.input(Ext::freqref) = static_cast<T>(1.0);
      }

      template <typename T>
      void setAnswerKeyState(PhasorDynamics::Controller::Repca<T, IdxT>& repca) const
      {
        // Every smooth-transition argument keeps a saturation margin, and
        // every clamp that must pass its input through sits at the midpoint
        // of its limits or well inside them, so each row carries its ideal value.
        setState(repca,
                 {{Vars::VMEAS, 0.85},
                  {Vars::QMEAS, 0.45},
                  {Vars::XQPI, 0.0},
                  {Vars::XQLAG, -0.05},
                  {Vars::PMEAS, 0.3},
                  {Vars::XPPI, 1.85},
                  {Vars::PREF, 0.35},
                  {Vars::V, 1.5},
                  {Vars::VLDC, 1.0},
                  {Vars::VDROOP, 1.6},
                  {Vars::VCTRL, 0.95},
                  {Vars::SFRZ, 0.5},
                  {Vars::ERQ, 0.83},
                  {Vars::ERQDB, 0.05},
                  {Vars::ERQLIM, 0.025},
                  {Vars::QPI, 0.1},
                  {Vars::EF, 0.8},
                  {Vars::EP, 2.0},
                  {Vars::EPLIM, -0.5},
                  {Vars::PPI, 0.9}});
        setDerivative(repca,
                      {{Vars::VMEAS, 0.1},
                       {Vars::QMEAS, -0.2},
                       {Vars::XQPI, 0.3},
                       {Vars::XQLAG, -0.4},
                       {Vars::PMEAS, 0.5},
                       {Vars::XPPI, -0.6},
                       {Vars::PREF, 0.7}});
      }

      bool defaultsMatchDocumentedValues() const
      {
        const auto withOperatingPoint = [](const Data& data)
        {
          return withInitialValues(data,
                                   {{InitialValue::qext, 0.1},
                                    {InitialValue::pext, 0.2},
                                    {InitialValue::p, 0.2},
                                    {InitialValue::q, 0.1}});
        };

        Fixture<ScalarT> implicit_defaults(withOperatingPoint(makeMinimalData()), 0.9, 0.4);
        Fixture<ScalarT> explicit_defaults(withOperatingPoint(makeExplicitDefaultData()), 0.9, 0.4);
        implicit_defaults.attachAllInputs();
        explicit_defaults.attachAllInputs();

        bool success = implicit_defaults.initialize() && explicit_defaults.initialize();
        if (!success)
        {
          std::cout << "REPCA documented-default comparison failed to initialize\n";
          return false;
        }

        implicit_defaults.repca.gather();
        if (implicit_defaults.repca.evaluateResidual() != 0)
        {
          success = false;
        }
        explicit_defaults.repca.gather();
        if (explicit_defaults.repca.evaluateResidual() != 0)
        {
          success = false;
        }
        if (!vectorsMatch(implicit_defaults.repca.y(),
                          explicit_defaults.repca.y(),
                          "documented-default state"))
        {
          success = false;
        }
        if (!vectorsMatch(implicit_defaults.repca.yp(),
                          explicit_defaults.repca.yp(),
                          "documented-default derivative"))
        {
          success = false;
        }
        if (!vectorsMatch(implicit_defaults.repca.getResidual(),
                          explicit_defaults.repca.getResidual(),
                          "documented-default residual"))
        {
          success = false;
        }
        for (auto variant : Utilities::enum_values<Ext>())
        {
          const auto port     = static_cast<size_t>(variant);
          const auto variable = static_cast<Ext>(port);
          if (!rowMatches(implicit_defaults.input(variable),
                          explicit_defaults.input(variable),
                          "documented-default signal",
                          port,
                          ""))
          {
            success = false;
          }
        }

        setAnswerKeyInputs(implicit_defaults);
        setAnswerKeyInputs(explicit_defaults);
        setAnswerKeyState(implicit_defaults.repca);
        setAnswerKeyState(explicit_defaults.repca);
        implicit_defaults.repca.gather();
        if (implicit_defaults.repca.evaluateResidual() != 0)
        {
          success = false;
        }
        explicit_defaults.repca.gather();
        if (explicit_defaults.repca.evaluateResidual() != 0)
        {
          success = false;
        }
        if (!vectorsMatch(implicit_defaults.repca.getResidual(),
                          explicit_defaults.repca.getResidual(),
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
        return configurationRejected(
            [&]()
            {
              Fixture<ScalarT> fixture(data);
              fixture.attachAllInputs();
              return fixture.repca.verify();
            });
      }

      template <Ext variable>
      bool unlinkedSignalRejected() const
      {
        Fixture<ScalarT> fixture(makeData());
        fixture.attachAllInputs();
        Signals::SignalConnector<ScalarT, IdxT> unlinked_node;
        fixture.repca.getPorts().in.template get<variable>().connect(&unlinked_node);
        return !fixture.repca.verify().passed();
      }

      template <typename T>
      void setState(PhasorDynamics::Controller::Repca<T, IdxT>& repca,
                    std::initializer_list<VariableValue>        values) const
      {
        auto* y = repca.y().getData();
        for (const auto& [variable, value] : values)
        {
          y[index(variable)] = static_cast<T>(value);
        }
        repca.y().setDataUpdated();
      }

      template <typename T>
      void setDerivative(PhasorDynamics::Controller::Repca<T, IdxT>& repca,
                         std::initializer_list<VariableValue>        values) const
      {
        auto* yp = repca.yp().getData();
        for (const auto& [variable, value] : values)
        {
          yp[index(variable)] = static_cast<T>(value);
        }
        repca.yp().setDataUpdated();
      }

      static const char* variableName(Vars variable)
      {
        static constexpr std::array<const char*, Utilities::enum_size<Vars>()> names{{
            "VMEAS",
            "QMEAS",
            "XQPI",
            "XQLAG",
            "PMEAS",
            "XPPI",
            "PREF",
            "V",
            "VLDC",
            "VDROOP",
            "VCTRL",
            "SFRZ",
            "ERQ",
            "ERQDB",
            "ERQLIM",
            "QPI",
            "EF",
            "EP",
            "EPLIM",
            "PPI",
        }};
        return names[index(variable)];
      }

      static bool variableMatches(RealT       actual,
                                  RealT       expected,
                                  const char* what,
                                  Vars        variable,
                                  const char* context,
                                  RealT       tolerance = kTol)
      {
        if (isEqual(actual, expected, tolerance))
        {
          return true;
        }
        std::cout << "REPCA " << what << ' ' << variableName(variable);
        if (context[0] != '\0')
        {
          std::cout << ' ' << context;
        }
        std::cout << " mismatch: "
                  << std::setprecision(std::numeric_limits<RealT>::max_digits10)
                  << actual << " != " << expected << '\n';
        return false;
      }

      static bool rowMatches(RealT       actual,
                             RealT       expected,
                             const char* what,
                             size_t      row,
                             const char* context,
                             RealT       tolerance = kTol)
      {
        if (isEqual(actual, expected, tolerance))
        {
          return true;
        }
        std::cout << "REPCA " << what << " row " << row;
        if (context[0] != '\0')
        {
          std::cout << ' ' << context;
        }
        std::cout << " mismatch: " << std::setprecision(std::numeric_limits<RealT>::max_digits10) << actual
                  << " != " << expected << '\n';
        return false;
      }

      bool scalarMatches(RealT       actual,
                         RealT       expected,
                         const char* label,
                         RealT       tolerance = kTol) const
      {
        if (isEqual(actual, expected, tolerance))
        {
          return true;
        }
        std::cout << label << " mismatch: " << std::setprecision(std::numeric_limits<RealT>::max_digits10) << actual
                  << " != " << expected << '\n';
        return false;
      }

      bool monitorMatches(const RepcaT&               repca,
                          const std::array<RealT, 5>& expected,
                          const char*                 context) const
      {
        RealT                                     time = 0.0;
        Model::VariableMonitorController<ScalarT> monitor(time);
        monitor.addMonitor(repca.getMonitor());
        std::stringstream output;
        monitor.addSink({Model::VariableMonitorFormat::CSV}, output);
        monitor.start();
        monitor.print();
        monitor.stop();

        std::string header;
        std::string values_line;
        std::getline(output, header);
        std::getline(output, values_line);

        bool success =
            header == "t,Repca_repca_test_qext,Repca_repca_test_pext,"
                      "Repca_repca_test_vmeas,Repca_repca_test_qmeas,"
                      "Repca_repca_test_pmeas";

        const auto values = Tokenizer<RealT>(values_line, ',')();
        if (values.size() != expected.size() + 1)
        {
          std::cout << "REPCA monitor emitted " << values.size()
                    << " values instead of " << expected.size() + 1 << '\n';
          return false;
        }

        for (size_t i = 0; i < expected.size(); ++i)
        {
          if (!rowMatches(values[i + 1],
                          expected[i],
                          "monitor",
                          i,
                          context))
          {
            success = false;
          }
        }
        return success;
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

      bool scalarPreserved(RealT actual, RealT expected, const char* label) const
      {
        if (preserved(actual, expected))
        {
          return true;
        }
        std::cout << label << " changed: " << std::setprecision(std::numeric_limits<RealT>::max_digits10) << actual
                  << " != " << expected << '\n';
        return false;
      }

      static bool valueUnchanged(RealT       actual,
                                 RealT       expected,
                                 const char* what,
                                 size_t      index)
      {
        if (preserved(actual, expected))
        {
          return true;
        }
        std::cout << "REPCA " << what << ' ' << index
                  << " changed: " << std::setprecision(std::numeric_limits<RealT>::max_digits10) << actual
                  << " != " << expected << '\n';
        return false;
      }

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

          if (!variableMatches(static_cast<RealT>(vector_values[row]),
                               expected,
                               what,
                               variable,
                               context))
          {
            success = false;
          }
        }
        return success;
      }

      bool residualsMatch(const RepcaT&                        repca,
                          std::initializer_list<VariableValue> values,
                          const char*                          context = "") const
      {
        return rowsMatch(repca.getResidual(), values, "residual", context);
      }

      template <size_t size>
      bool residualsMatch(const RepcaT&                          repca,
                          const std::array<VariableValue, size>& values,
                          const char*                            context = "") const
      {
        return rowsMatch(repca.getResidual(), values, "residual", context);
      }

      bool stateMatches(const RepcaT&                        repca,
                        std::initializer_list<VariableValue> values,
                        const char*                          context = "") const
      {
        return rowsMatch(repca.y(), values, "state", context);
      }

      template <size_t size>
      bool stateMatches(const RepcaT&                          repca,
                        const std::array<VariableValue, size>& values,
                        const char*                            context = "") const
      {
        return rowsMatch(repca.y(), values, "state", context);
      }

      bool allResidualsWithinInitTolerance(const RepcaT& repca) const
      {
        bool        success = true;
        const auto* f       = repca.getResidual().getData();
        const auto* yp      = repca.yp().getData();
        for (size_t row = 0; row < Utilities::enum_size<Vars>(); ++row)
        {
          const auto variable = static_cast<Vars>(row);
          if (!variableMatches(f[row],
                               0.0,
                               "residual",
                               variable,
                               "at rest",
                               kRestTol))
          {
            success = false;
          }
          if (!valueUnchanged(yp[row], 0.0, "derivative", row))
          {
            success = false;
          }
        }
        return success;
      }

      template <typename LeftVectorT, typename RightVectorT>
      bool vectorsMatch(const LeftVectorT&  left,
                        const RightVectorT& right,
                        const char*         what) const
      {
        if (left.getSize() != right.getSize())
        {
          std::cout << "REPCA " << what << " size mismatch\n";
          return false;
        }
        bool        success      = true;
        const auto* left_values  = left.getData();
        const auto* right_values = right.getData();
        for (size_t row = 0; row < static_cast<size_t>(left.getSize()); ++row)
        {
          if (!rowMatches(static_cast<RealT>(left_values[row]),
                          static_cast<RealT>(right_values[row]),
                          what,
                          row,
                          ""))
          {
            success = false;
          }
        }
        return success;
      }

      std::vector<DependencyTracking::Variable::DependencyMap> expectedJacobian() const
      {
        return {
            {{index(Vars::VMEAS), -6.0}, {index(Vars::VCTRL), 5.0}},
            {{index(Vars::QMEAS), -6.0}, {externalColumn(index(Ext::q)), 10.0}},
            {{index(Vars::XQPI), -1.75},
             {index(Vars::SFRZ), 0.15},
             {index(Vars::ERQLIM), 0.0},
             {index(Vars::QPI), 0.75}},
            {{index(Vars::XQLAG), -1.4}, {index(Vars::QPI), 0.4}},
            {{index(Vars::PMEAS), -3.5}, {externalColumn(index(Ext::p)), 5.0}},
            {{index(Vars::XPPI), -35.0 / 17.0},
             {index(Vars::EPLIM), 0.0},
             {index(Vars::PPI), 18.0 / 17.0}},
            {{index(Vars::PREF), -3.0}, {index(Vars::PPI), 2.0}},
            {{index(Vars::V), -3.0}, {kBusVrColumn, 1.8}, {kBusViColumn, 0.8}},
            {{index(Vars::VLDC), -2.0},
             {kBusVrColumn, 1.96},
             {kBusViColumn, 0.52},
             {externalColumn(index(Ext::ir)), -0.1096},
             {externalColumn(index(Ext::ii)), 0.0968}},
            {{index(Vars::V), 1.0}, {index(Vars::VDROOP), -1.0}, {externalColumn(index(Ext::q)), 0.8}},
            {{index(Vars::VLDC), 1.0},
             {index(Vars::VDROOP), 0.0},
             {index(Vars::VCTRL), -1.0}},
            {{index(Vars::V), 0.0}, {index(Vars::SFRZ), -1.0}},
            {{index(Vars::VMEAS), -1.0},
             {index(Vars::QMEAS), 0.0},
             {index(Vars::ERQ), -1.0},
             {externalColumn(index(Ext::vref)), 1.0},
             {externalColumn(index(Ext::qref)), 0.0}},
            {{index(Vars::ERQ), 1.0}, {index(Vars::ERQDB), -1.0}},
            {{index(Vars::ERQDB), 1.0}, {index(Vars::ERQLIM), -1.0}},
            {{index(Vars::XQPI), 1.0}, {index(Vars::ERQLIM), 2.0}, {index(Vars::QPI), -1.0}},
            {{index(Vars::EF), -1.0},
             {externalColumn(index(Ext::freq)), -1.0},
             {externalColumn(index(Ext::freqref)), 1.0}},
            {{index(Vars::PMEAS), -1.0},
             {index(Vars::EF), 1.0},
             {index(Vars::EP), -1.0},
             {externalColumn(index(Ext::pref)), 2.0}},
            {{index(Vars::EP), 0.0}, {index(Vars::EPLIM), -1.0}},
            {{index(Vars::XPPI), 1.0}, {index(Vars::EPLIM), 1.7}, {index(Vars::PPI), -1.0}},
        };
      }

      std::vector<DependencyTracking::Variable::DependencyMap> expectedJacobianAllFlagsOff() const
      {
        auto expected                = expectedJacobian();
        expected[index(Vars::VCTRL)] = {
            {index(Vars::VLDC), 0.0},
            {index(Vars::VDROOP), 1.0},
            {index(Vars::VCTRL), -1.0},
        };
        expected[index(Vars::ERQ)] = {
            {index(Vars::VMEAS), 0.0},
            {index(Vars::QMEAS), -1.0},
            {index(Vars::ERQ), -1.0},
            {externalColumn(index(Ext::vref)), 0.0},
            {externalColumn(index(Ext::qref)), 2.0},
        };
        expected[index(Vars::EP)] = {
            {index(Vars::PMEAS), 0.0},
            {index(Vars::EF), 0.0},
            {index(Vars::EP), -1.0},
            {externalColumn(index(Ext::pref)), 0.0},
        };
        return expected;
      }

      std::vector<DependencyTracking::Variable::DependencyMap> expectedJacobianNonunitAlpha() const
      {
        auto expected                                    = expectedJacobian();
        expected[index(Vars::VMEAS)][index(Vars::VMEAS)] = -7.5;
        expected[index(Vars::QMEAS)][index(Vars::QMEAS)] = -7.5;
        expected[index(Vars::XQPI)][index(Vars::XQPI)]   = -3.25;
        expected[index(Vars::XQLAG)][index(Vars::XQLAG)] = -2.9;
        expected[index(Vars::PMEAS)][index(Vars::PMEAS)] = -5.0;
        expected[index(Vars::XPPI)][index(Vars::XPPI)]   = -121.0 / 34.0;
        expected[index(Vars::PREF)][index(Vars::PREF)]   = -4.5;
        return expected;
      }

      bool jacobianRowMatches(
          const DependencyTracking::Variable::DependencyMap& actual,
          const DependencyTracking::Variable::DependencyMap& expected,
          size_t                                             row,
          const char*                                        source,
          RealT                                              tolerance) const
      {
        if (isEqual(actual, expected, tolerance))
        {
          return true;
        }

        std::cout << "REPCA " << source << " Jacobian row " << row
                  << " mismatch\n";
        return false;
      }

      bool jacobianMatches(
          const std::vector<DependencyTracking::Variable::DependencyMap>& actual,
          const std::vector<DependencyTracking::Variable::DependencyMap>& expected,
          const char*                                                     source,
          RealT                                                           tolerance) const
      {
        if (actual.size() != expected.size())
        {
          std::cout << "REPCA " << source << " Jacobian row-count mismatch\n";
          return false;
        }

        bool success = true;
        for (size_t row = 0; row < Utilities::enum_size<Vars>(); ++row)
        {
          if (!jacobianRowMatches(actual[row], expected[row], row, source, tolerance))
          {
            success = false;
          }
        }
        return success;
      }

      /// @todo Remove and setup the test to not rely on explicit variable numbering
      void numberVariables(Fixture<DependencyTracking::Variable>& fixture) const
      {
        auto* y     = fixture.repca.y().getData();
        auto* yp    = fixture.repca.yp().getData();
        auto* bus_y = fixture.bus.y().getData();

        for (size_t row = 0; row < Utilities::enum_size<Vars>(); ++row)
        {
          y[row].setVariableNumber(2 * row);
          yp[row].setVariableNumber(2 * row + 1);
        }
        for (size_t row = 0; row < static_cast<size_t>(fixture.bus.size()); ++row)
        {
          bus_y[row].setVariableNumber(2 * (kBusVrColumn + row));
        }
        for (auto variable : Utilities::enum_values<Ext>())
        {
          fixture.input(variable).setVariableNumber(2 * fixture.inputIndex(variable));
        }

        fixture.repca.y().setDataUpdated();
        fixture.repca.yp().setDataUpdated();
        fixture.bus.y().setDataUpdated();
      }

      std::vector<DependencyTracking::Variable::DependencyMap> dependencyTrackingJacobian(
          const Data& data,
          TestStatus& success,
          RealT       alpha = 1.0) const
      {
        using DepVar = DependencyTracking::Variable;

        Fixture<DepVar> fixture(data, kStateVr, kStateVi);
        fixture.attachAllInputs();
        setAnswerKeyInputs(fixture);
        success *= fixture.prepare(0.0, 0.0);
        setAnswerKeyState(fixture.repca);
        numberVariables(fixture);
        fixture.repca.updateTime(0.0, alpha);
        fixture.repca.gather();
        success *= (fixture.repca.evaluateResidual() == 0);
        success *= (fixture.repca.evaluateJacobian() == 0);

        return MapFromCsr(fixture.repca.getCsrJacobian());
      }

#ifdef GRIDKIT_ENABLE_ENZYME
      std::vector<DependencyTracking::Variable::DependencyMap> enzymeJacobian(
          const Data& data,
          TestStatus& success,
          RealT       alpha = 1.0) const
      {
        Fixture<ScalarT> fixture(data, kStateVr, kStateVi);
        fixture.attachAllInputs();
        setAnswerKeyInputs(fixture);
        success *= fixture.prepare(0.0, 0.0);

        for (IdxT row = 0; row < fixture.bus.size(); ++row)
        {
          fixture.bus.setVariableIndex(row, fixture.repca.size() + row);
        }

        setAnswerKeyState(fixture.repca);
        fixture.repca.updateTime(0.0, alpha);
        fixture.repca.gather();
        success *= (fixture.repca.evaluateResidual() == 0);
        success *= (fixture.repca.setIndices() == 0);
        success *= (fixture.repca.evaluateJacobian() == 0);
        success *= (fixture.repca.constructCsr() == 0);

        return MapFromCsr(fixture.repca.getCsrJacobian());
      }
#endif
    };
  } // namespace Testing
} // namespace GridKit
