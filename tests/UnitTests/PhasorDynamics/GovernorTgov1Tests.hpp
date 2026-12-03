#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <optional>
#include <stdexcept>
#include <vector>

#include <nlohmann/json.hpp>

#include <GridKit/AutomaticDifferentiation/DependencyTracking/Variable.hpp>
#include <GridKit/Definitions.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/Bus.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/BusData.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/BusInfinite.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/Tgov1/Tgov1.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENROU/Genrou.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENROU/GenrouData.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModelData.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModelDataJSONParser.hpp>
#include <GridKit/Testing/TestHelpers.hpp>
#include <GridKit/Testing/Testing.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>
#include <GridKit/Utilities/MapFromCsr.hpp>

namespace GridKit
{
  namespace Testing
  {
    using Log = ::GridKit::Utilities::Logger;

    template <class ScalarT, typename IdxT>
    class GovernorTgov1Tests
    {
    private:
      using RealT                   = typename PhasorDynamics::Component<ScalarT, IdxT>::RealT;
      using real_type               = typename PhasorDynamics::Component<ScalarT, IdxT>::RealT;
      static constexpr ScalarT tol_ = 10 * std::numeric_limits<ScalarT>::epsilon();

    public:
      GovernorTgov1Tests()  = default;
      ~GovernorTgov1Tests() = default;

      TestOutcome constructor()
      {
        TestStatus success = true;

        PhasorDynamics::Bus<ScalarT, IdxT> bus(1.0, 0.0);

        PhasorDynamics::Governor::Tgov1<ScalarT, IdxT>* gov =
            new PhasorDynamics::Governor::Tgov1<ScalarT, IdxT>(PhasorDynamics::Governor::Tgov1Data<RealT, IdxT>{});

        success *= (gov != nullptr);

        if (gov)
        {
          delete gov;
        }

        return success.report(__func__);
      }

      /**
       * For Tgov:
       * This section is the updated residual, not residual initialization.
       */

      TestOutcome residual()
      {
        TestStatus success = true;

        using BusType      = PhasorDynamics::BusData<ScalarT, IdxT>::BusType;
        using GenrouDataT  = PhasorDynamics::GenrouData<ScalarT, IdxT>;
        using Parameter    = typename GenrouDataT::Parameters;
        using InitialValue = typename GenrouDataT::InitialValues;
        using Buses        = typename GenrouDataT::Buses;

        PhasorDynamics::BusData<ScalarT, IdxT> busdata;
        busdata.bus_id   = 0;
        busdata.bus_type = BusType::DEFAULT;

        busdata.initial_values[PhasorDynamics::BusInitialValues::Vr] = 1.0;
        busdata.initial_values[PhasorDynamics::BusInitialValues::Vi] = 0.0;

        PhasorDynamics::GenrouData<ScalarT, IdxT> gendata;
        gendata.buses[Buses::bus] = 0;

        gendata.parameters[Parameter::H]     = 3.;
        gendata.parameters[Parameter::D]     = 0.;
        gendata.parameters[Parameter::Ra]    = 0.;
        gendata.parameters[Parameter::Tdop]  = 7.;
        gendata.parameters[Parameter::Tdopp] = .04;
        gendata.parameters[Parameter::Tqopp] = .05;
        gendata.parameters[Parameter::Tqop]  = .75;
        gendata.parameters[Parameter::Xd]    = 2.1;
        gendata.parameters[Parameter::Xdp]   = 0.2;
        gendata.parameters[Parameter::Xdpp]  = 0.18;
        gendata.parameters[Parameter::Xq]    = 0.5;
        gendata.parameters[Parameter::Xqp]   = 0.5;
        gendata.parameters[Parameter::Xqpp]  = 0.18;
        gendata.parameters[Parameter::Xl]    = 0.15;
        gendata.parameters[Parameter::S10]   = 0.;
        gendata.parameters[Parameter::S12]   = 0.;

        // Terminal current of 1 + j0.05013 p.u. at the 1 + j0 bus
        gendata.initial_values[InitialValue::ir] = 1.;
        gendata.initial_values[InitialValue::ii] = -0.05013;

        PhasorDynamics::Bus<ScalarT, IdxT>             bus(busdata);
        PhasorDynamics::SignalNode<ScalarT, IdxT>      pmech;
        PhasorDynamics::SignalNode<ScalarT, IdxT>      omega;
        PhasorDynamics::Genrou<ScalarT, IdxT>          gen(&bus, gendata);
        PhasorDynamics::Governor::Tgov1<ScalarT, IdxT> gov(PhasorDynamics::Governor::Tgov1Data<RealT, IdxT>{});
        gen.getPorts().in.template port<PhasorDynamics::GenrouSignalInputs::pmech>().connect(&pmech);
        gen.getPorts().out.template port<PhasorDynamics::GenrouSignalOutputs::speed>().connect(&omega);
        gov.getPorts().out.template port<PhasorDynamics::Governor::Tgov1SignalOutputs::pmech>().connect(&pmech);
        gov.getPorts().in.template port<PhasorDynamics::Governor::Tgov1SignalInputs::speed>().connect(&omega);

        // Test answer keys
        const std::vector<ScalarT> res_answer = {static_cast<ScalarT>(2.0) / static_cast<ScalarT>(15.0),
                                                 -2.0,
                                                 static_cast<ScalarT>(1.0) / static_cast<ScalarT>(3.0)};

        bus.allocate();
        gen.allocate();
        gov.allocate();

        bus.initialize();
        gen.initialize();
        gov.initialize();

        bus.evaluateResidual();
        gen.evaluateResidual();
        gov.evaluateResidual();

        // Set variable values matching the answer key
        auto* y  = gov.y().getData();
        auto* yp = gov.yp().getData();

        y[0] = 1.0;                                                     // Ptx
        y[1] = 1.0;                                                     // Pv
        y[2] = static_cast<ScalarT>(10.0) / static_cast<ScalarT>(15.0); // Pmech

        // Set derivative values matching the answer key
        yp[0] = static_cast<ScalarT>(8.0) / static_cast<ScalarT>(15.0); // ptx_dot
        yp[1] = 2.0;                                                    // pv_dot

        gov.y().setDataUpdated();
        gov.yp().setDataUpdated();
        gov.evaluateResidual();
        auto&       residual      = gov.getResidual();
        const auto* residual_data = residual.getData();

        for (size_t i = 0; i < res_answer.size(); ++i)
        {
          if (!isEqual(residual_data[i], res_answer[i], tol_))
          {
            std::cout << "Incorrect result for residual " << i << ": "
                      << residual_data[i] << " != " << res_answer[i] << "\n";
            success = false;
            break;
          }
        }

        return success.report(__func__);
      }

      /**
       * @brief Checks residual evaluation.
       *
       * The test instantiates and initializes Genrou model. Properly
       * initialized model should have residual equal to zero within machine
       * precision.
       *
       * @return TestOutcome - whether test was successful
       *
       * (Verifies the residual evaluates to zero for the initial conditions)
       */
      TestOutcome zeroInitialResidual()
      {
        TestStatus success = true;

        using BusType      = typename PhasorDynamics::BusData<ScalarT, IdxT>::BusType;
        using GenrouDataT  = PhasorDynamics::GenrouData<ScalarT, IdxT>;
        using Parameter    = typename GenrouDataT::Parameters;
        using InitialValue = typename GenrouDataT::InitialValues;
        using Buses        = typename GenrouDataT::Buses;

        PhasorDynamics::BusData<ScalarT, IdxT> busdata;
        busdata.bus_id   = 0;
        busdata.bus_type = BusType::DEFAULT;

        busdata.initial_values[PhasorDynamics::BusInitialValues::Vr] = 1.0;
        busdata.initial_values[PhasorDynamics::BusInitialValues::Vi] = 0.0;

        PhasorDynamics::GenrouData<ScalarT, IdxT> gendata;
        gendata.buses[Buses::bus] = 0;

        gendata.parameters[Parameter::H]     = 3.;
        gendata.parameters[Parameter::D]     = 0.;
        gendata.parameters[Parameter::Ra]    = 0.;
        gendata.parameters[Parameter::Tdop]  = 7.;
        gendata.parameters[Parameter::Tdopp] = .04;
        gendata.parameters[Parameter::Tqopp] = .05;
        gendata.parameters[Parameter::Tqop]  = .75;
        gendata.parameters[Parameter::Xd]    = 2.1;
        gendata.parameters[Parameter::Xdp]   = 0.2;
        gendata.parameters[Parameter::Xdpp]  = 0.18;
        gendata.parameters[Parameter::Xq]    = 0.5;
        gendata.parameters[Parameter::Xqp]   = 0.5;
        gendata.parameters[Parameter::Xqpp]  = 0.18;
        gendata.parameters[Parameter::Xl]    = 0.15;
        gendata.parameters[Parameter::S10]   = 0.;
        gendata.parameters[Parameter::S12]   = 0.;

        // Terminal current of 1 + j0.05013 p.u. at the 1 + j0 bus
        gendata.initial_values[InitialValue::ir] = 1.;
        gendata.initial_values[InitialValue::ii] = -0.05013;

        PhasorDynamics::Bus<ScalarT, IdxT>             bus(busdata);
        PhasorDynamics::SignalNode<ScalarT, IdxT>      pmech;
        PhasorDynamics::SignalNode<ScalarT, IdxT>      omega;
        PhasorDynamics::Genrou<ScalarT, IdxT>          gen(&bus, gendata);
        // Create governor to be tested
        PhasorDynamics::Governor::Tgov1<ScalarT, IdxT> gov(PhasorDynamics::Governor::Tgov1Data<RealT, IdxT>{});
        gen.getPorts().in.template port<PhasorDynamics::GenrouSignalInputs::pmech>().connect(&pmech);
        gen.getPorts().out.template port<PhasorDynamics::GenrouSignalOutputs::speed>().connect(&omega);
        gov.getPorts().out.template port<PhasorDynamics::Governor::Tgov1SignalOutputs::pmech>().connect(&pmech);
        gov.getPorts().in.template port<PhasorDynamics::Governor::Tgov1SignalInputs::speed>().connect(&omega);

        bus.allocate();
        gov.allocate();
        gen.allocate();

        bus.initialize();
        gen.initialize();
        gov.initialize();

        bus.evaluateResidual();
        gen.evaluateResidual();
        gov.evaluateResidual();

        // Require results to be within machine precision
        auto tol = 10 * std::numeric_limits<RealT>::epsilon();

        const auto& f      = gov.getResidual();
        const auto* f_data = f.getData();
        for (std::size_t i = 0; i < f.getSize(); ++i)
        {
          if (!isEqual(f_data[i], 0.0, tol))
            success = false;
        }

        return success.report(__func__);
      }

      /// Standalone TGOV1 initialized from state pmech, with no machine
      TestOutcome standaloneFromPmech()
      {
        TestStatus success = true;

        // pmech = 0.6 on a 100 MVA system and a 100 MVA turbine, R = 0.05
        const auto result = runStandalone(govData({{InitialValue::pmech, RealT{0.6}}}));

        success *= (result.status == 0);
        success *= isSteadyState(result, 0.6, 0.6, 0.03);

        return success.report(__func__);
      }

      /// Standalone TGOV1 initialized from state pref, with no machine
      TestOutcome standaloneFromPref()
      {
        TestStatus success = true;

        const auto result = runStandalone(govData({{InitialValue::pref, RealT{0.03}}}));

        success *= (result.status == 0);
        success *= isSteadyState(result, 0.6, 0.6, 0.03);

        return success.report(__func__);
      }

      /// Speed deviation and turbine damping enter both derivations
      TestOutcome nonzeroSpeedDeviation()
      {
        TestStatus success = true;

        // Pv = 0.6 + 0.5 * 0.01 = 0.605, Pref = 0.01 + 0.05 * 0.605 = 0.04025
        const RealT omega = 0.01;

        auto from_pmech = govData({{InitialValue::pmech, RealT{0.6}}});
        auto from_pref  = govData({{InitialValue::pref, RealT{0.04025}}});

        from_pmech.parameters[Parameter::Dt] = 0.5;
        from_pref.parameters[Parameter::Dt]  = 0.5;

        const auto a = runStandalone(from_pmech, omega);
        const auto b = runStandalone(from_pref, omega);

        success *= (a.status == 0) && isSteadyState(a, 0.605, 0.6, 0.04025);
        success *= (b.status == 0) && isSteadyState(b, 0.605, 0.6, 0.04025);

        return success.report(__func__);
      }

      /// pmech and pref are on system base, the valve on the Trate base
      TestOutcome componentAndSystemBases()
      {
        TestStatus success = true;

        // 0.4 p.u. on 100 MVA is 0.8 p.u. on a 50 MVA turbine; the reference
        // 0.05 * 0.8 = 0.04 on component base is 0.02 on system base
        auto from_pmech = govData({{InitialValue::pmech, RealT{0.4}}});
        auto from_pref  = govData({{InitialValue::pref, RealT{0.02}}});

        from_pmech.parameters[Parameter::Trate] = 50.0;
        from_pref.parameters[Parameter::Trate]  = 50.0;

        const auto a = runStandalone(from_pmech);
        const auto b = runStandalone(from_pref);

        success *= (a.status == 0) && isSteadyState(a, 0.8, 0.4, 0.02);
        success *= (b.status == 0) && isSteadyState(b, 0.8, 0.4, 0.02);

        // The same pmech on a 200 MVA system base doubles the valve position
        const auto c  = runStandalone(govData({{InitialValue::pmech, RealT{0.4}}}), std::nullopt, std::nullopt, 200.0e6);
        success      *= (c.status == 0) && isSteadyState(c, 0.8, 0.4, 0.02);

        // With no speed deviation or damping, Pref = R * Pm on system base
        // whatever the turbine rating
        const auto d  = runStandalone(govData({{InitialValue::pref, RealT{0.02}}}), std::nullopt, std::nullopt, 200.0e6);
        success      *= (d.status == 0) && isSteadyState(d, 0.8, 0.4, 0.02);

        return success.report(__func__);
      }

      /// Initial values implying a valve position outside its limits are rejected
      TestOutcome valveLimitViolations()
      {
        TestStatus success = true;

        // Pv = 1.2 > Pvmax = 1
        success *= (runStandalone(govData({{InitialValue::pmech, RealT{1.2}}})).status != 0);
        // Pv = (0.05 - 0.1) / 0.05 = -1 < Pvmin = 0
        success *= (runStandalone(govData({{InitialValue::pref, RealT{-0.05}}}), 0.1).status != 0);
        // At the limit is accepted
        success *= (runStandalone(govData({{InitialValue::pmech, RealT{1.0}}})).status == 0);

        return success.report(__func__);
      }

      /// Nonfinite or non-numeric initial values are rejected on construction
      TestOutcome invalidInitialValues()
      {
        TestStatus success = true;

        using Tgov1T = PhasorDynamics::Governor::Tgov1<ScalarT, IdxT>;

        const RealT nan = std::numeric_limits<RealT>::quiet_NaN();
        const RealT inf = std::numeric_limits<RealT>::infinity();

        for (const auto key : {InitialValue::pmech, InitialValue::pref})
        {
          for (const RealT bad : {nan, inf, -inf})
          {
            const auto data  = govData({{key, bad}});
            success         *= throws<std::invalid_argument>([&]()
                                                     { Tgov1T gov(data); });
          }

          Tgov1DataT data;
          data.initial_values[key]  = true;
          success                  *= throws<std::invalid_argument>([&]()
                                                   { Tgov1T gov(data); });
        }

        return success.report(__func__);
      }

      /// Redundant pmech and pref must agree
      TestOutcome inconsistentInitialValues()
      {
        TestStatus success = true;

        const auto consistent  = runStandalone(govData({{InitialValue::pmech, RealT{0.6}},
                                                        {InitialValue::pref, RealT{0.03}}}));
        success               *= (consistent.status == 0) && isSteadyState(consistent, 0.6, 0.6, 0.03);

        const auto inconsistent  = runStandalone(govData({{InitialValue::pmech, RealT{0.6}},
                                                          {InitialValue::pref, RealT{0.05}}}));
        success                 *= (inconsistent.status != 0);

        return success.report(__func__);
      }

      /// A connected pref source owns pref; a state pref for TGOV1 is rejected
      /// rather than silently overwriting the source
      TestOutcome connectedReferenceSignal()
      {
        TestStatus success = true;

        const RealT source = 0.123;

        // State pmech with a connected pref: pref is derived and written back to
        // the source, as without a state (pref port Init: Unknown)
        const auto derived  = runStandalone(govData({{InitialValue::pmech, RealT{0.6}}}), std::nullopt, source);
        success            *= (derived.status == 0) && isSteadyState(derived, 0.6, 0.6, 0.03);
        success            *= isEqual(derived.pref_source, RealT{0.03}, tol_);

        // The source receives the reference on system base: 0.3 p.u. on 100 MVA
        // is 0.6 on a 50 MVA turbine, so Pref is 0.03 on component base and
        // 0.015 on system base
        auto half_rating                          = govData({{InitialValue::pmech, RealT{0.3}}});
        half_rating.parameters[Parameter::Trate]  = 50.0;
        const auto scaled                         = runStandalone(half_rating, std::nullopt, source);
        success                                  *= (scaled.status == 0) && isSteadyState(scaled, 0.6, 0.3, 0.015);
        success                                  *= isEqual(scaled.pref_source, RealT{0.015}, tol_);

        // State pref with a connected pref: rejected, source left untouched
        const auto rejected  = runStandalone(govData({{InitialValue::pref, RealT{0.03}}}), std::nullopt, source);
        success             *= (rejected.status != 0);
        success             *= (rejected.pref_source == source);

        return success.report(__func__);
      }

      /// With a machine seeding pmech, state values must agree with it
      TestOutcome generatorCoupledInitialization()
      {
        TestStatus success = true;

        // Reference: the machine-seeded value without any state
        const auto reference  = runCoupled(govData({}));
        success              *= (reference.status == 0);

        const RealT pmech = reference.y[PM];
        const RealT pref  = reference.pref;

        const auto with_pmech  = runCoupled(govData({{InitialValue::pmech, pmech}}));
        success               *= (with_pmech.status == 0) && isSteadyState(with_pmech, pmech, pmech, pref);

        const auto with_pref  = runCoupled(govData({{InitialValue::pref, pref}}));
        success              *= (with_pref.status == 0) && isSteadyState(with_pref, pmech, pmech, pref);

        success *= (runCoupled(govData({{InitialValue::pmech, pmech + 0.1}})).status != 0);
        success *= (runCoupled(govData({{InitialValue::pref, pref + 0.01}})).status != 0);

        return success.report(__func__);
      }

      /// A state pmech makes the result independent of whether the governor
      /// initializes before or after the machine
      TestOutcome initializationOrder()
      {
        TestStatus success = true;

        const auto  reference = runCoupled(govData({}));
        const RealT pmech     = reference.y[PM];

        const auto governor_first  = runCoupled(govData({{InitialValue::pmech, pmech}}), true);
        success                   *= (governor_first.status == 0);
        success                   *= isSteadyState(governor_first, pmech, pmech, reference.pref);

        return success.report(__func__);
      }

      /// TGOV1 entries of a JSON state file reach the model and initialize it
      TestOutcome stateFileInitialization()
      {
        TestStatus success = true;

        using nlohmann::json;
        using DataT = PhasorDynamics::SystemModelData<RealT, IdxT>;

        const json case_input = json::parse(R"({
          "header": {"case_name": "Tgov1State", "case_description": "", "case_comments": ""},
          "params": {"freq_base": 60.0, "va_base": 100000000.0},
          "buses": [],
          "signals": [{"signal_id": 0, "name": "Mechanical Power"}],
          "devices": [{"class": "Tgov1", "id": "gov", "ports": {"pmech": 0},
                       "params": {"Trate": 50.0, "R": 0.05}}]
        })");

        const json state = json::parse(R"({
          "buses": {},
          "devices": {"gov": {"pmech": 0.4, "pref": 0.02}}
        })");

        auto data = case_input.template get<DataT>();
        PhasorDynamics::applyState(state, data);

        success *= (data.gov.size() == 1);
        if (data.gov.size() == 1)
        {
          const auto& values  = data.gov[0].initial_values;
          success            *= (values.size() == 2);
          success            *= values.contains(InitialValue::pmech) && values.contains(InitialValue::pref);

          const auto result  = runStandalone(data.gov[0]);
          success           *= (result.status == 0) && isSteadyState(result, 0.8, 0.4, 0.02);
        }

        return success.report(__func__);
      }

      /// Repeating initialization at the same point, as allocate() and the
      /// integrator both do, keeps the machine value and a zero residual
      TestOutcome repeatedInitialization()
      {
        TestStatus success = true;

        const auto  reference = runCoupled(govData({}));
        const RealT pmech     = reference.y[PM];
        const RealT pref      = reference.pref;

        // Within the agreement tolerance but not bitwise equal to the machine
        const RealT pmech_near = pmech * (1.0 + 1.0e-9);
        const RealT pref_near  = pref * (1.0 + 1.0e-9);

        for (const auto& data : {govData({{InitialValue::pmech, pmech_near}}),
                                 govData({{InitialValue::pref, pref_near}}),
                                 govData({{InitialValue::pmech, pmech_near}, {InitialValue::pref, pref_near}})})
        {
          const auto twice  = runCoupled(data, false, 2);
          success          *= (twice.status == 0) && isSteadyState(twice, pmech, pmech, pref);
        }

        // Standalone: the second pass reproduces the first
        const auto standalone  = runStandalone(govData({{InitialValue::pref, RealT{0.03}}}), 0.0, std::nullopt, 100.0e6, std::nullopt, 2);
        success               *= (standalone.status == 0) && isSteadyState(standalone, 0.6, 0.6, 0.03);

        return success.report(__func__);
      }

      /// Nonfinite speed or machine-written pmech values are rejected, not
      /// propagated into the initial state
      TestOutcome nonfiniteConnectedSignals()
      {
        TestStatus success = true;

        const RealT nan = std::numeric_limits<RealT>::quiet_NaN();
        const RealT inf = std::numeric_limits<RealT>::infinity();

        for (const RealT bad : {nan, inf, -inf})
        {
          // Nonfinite speed deviation, with and without state values
          success *= (runStandalone(govData({}), bad, std::nullopt, 100.0e6, RealT{0.6}).status != 0);
          success *= (runStandalone(govData({{InitialValue::pmech, RealT{0.6}}}), bad).status != 0);
          success *= (runStandalone(govData({{InitialValue::pref, RealT{0.03}}}), bad).status != 0);

          // Nonfinite pmech written by a machine, with and without state values
          success *= (runStandalone(govData({}), 0.0, std::nullopt, 100.0e6, bad).status != 0);
          success *= (runStandalone(govData({{InitialValue::pmech, RealT{0.6}}}), 0.0, std::nullopt, 100.0e6, bad).status != 0);
          success *= (runStandalone(govData({{InitialValue::pref, RealT{0.03}}}), 0.0, std::nullopt, 100.0e6, bad).status != 0);
        }

        // A finite machine value is still accepted
        const auto finite  = runStandalone(govData({}), 0.0, std::nullopt, 100.0e6, RealT{0.6});
        success           *= (finite.status == 0) && isSteadyState(finite, 0.6, 0.6, 0.03);

        return success.report(__func__);
      }

      /// Finite inputs whose derived values overflow are rejected
      TestOutcome floatingPointOverflow()
      {
        TestStatus success = true;

        const RealT huge = std::numeric_limits<RealT>::max();

        // pmech * S_sys / Trate overflows
        auto tiny_base                          = govData({{InitialValue::pmech, huge}});
        tiny_base.parameters[Parameter::Trate]  = 1.0e-300;
        success                                *= (runStandalone(tiny_base).status != 0);

        // Pref - omega overflows
        success *= (runStandalone(govData({{InitialValue::pref, huge}}), -huge).status != 0);

        // Trate * 1e6 overflows to an infinite component base
        auto huge_base                          = govData({{InitialValue::pmech, RealT{0.6}}});
        huge_base.parameters[Parameter::Trate]  = 1.0e303;
        success                                *= (runStandalone(huge_base).status != 0);

        // An overflowing machine value never agrees with a finite state value
        success *= (runStandalone(govData({{InitialValue::pmech, huge}}), 0.0, std::nullopt, 100.0e6, -huge).status != 0);

        return success.report(__func__);
      }

      /// A machine that initializes after TGOV1 and disagrees with the state
      /// is caught on the next initialization pass
      TestOutcome reversedOrderConflict()
      {
        TestStatus success = true;

        const auto  reference = runCoupled(govData({}));
        const RealT pmech     = reference.y[PM];

        // Consistent values: governor first is fine on every pass
        success *= (runCoupled(govData({{InitialValue::pmech, pmech}}), true, 2).status == 0);

        // Conflicting values: the second pass detects the machine's overwrite
        success *= (runCoupled(govData({{InitialValue::pmech, pmech + 0.1}}), true, 2).status != 0);

        return success.report(__func__);
      }

      /// The residual reads a connected pref signal on system base
      TestOutcome prefSignalOnSystemBase()
      {
        TestStatus success = true;

        using namespace PhasorDynamics;
        using namespace PhasorDynamics::Governor;

        // 50 MVA turbine on a 100 MVA system with Pv = Pt = 0.8, Pm = 0.4
        Tgov1DataT data                   = govData({});
        data.parameters[Parameter::Trate] = 50.0;

        SignalNode<ScalarT, IdxT> pmech_node;
        SignalNode<ScalarT, IdxT> pref_node;
        ScalarT                   pref_value = 0.0;
        IdxT                      pref_index = 0;
        pref_node.link(&pref_value, &pref_index);

        Tgov1<ScalarT, IdxT> gov(data);
        gov.getPorts().out.template port<Tgov1SignalOutputs::pmech>().connect(&pmech_node);
        gov.getPorts().in.template port<Tgov1SignalInputs::pref>().connect(&pref_node);
        gov.allocate();

        auto* y = gov.y().getData();
        y[PTX]  = 0.8;
        y[PV]   = 0.8;
        y[PM]   = 0.4;
        gov.y().setDataUpdated();
        gov.yp().setToConst(0.0);

        // f_v = (-Pv + (S_sys / Trate) * Pref / R) / T1 with R = 0.05, T1 = 0.5
        const auto residualFor = [&](RealT pref_system)
        {
          pref_value = pref_system;
          gov.evaluateResidual();
          return static_cast<RealT>(gov.getResidual().getData()[PV]);
        };

        // 0.02 on system base is 0.04 on component base: steady state
        success *= std::abs(residualFor(0.02)) <= 100 * std::numeric_limits<RealT>::epsilon();
        // 0.03 on system base is 0.06 on component base: (-0.8 + 1.2) / 0.5
        success *= isEqual(residualFor(0.03), RealT{0.8}, tol_);

        return success.report(__func__);
      }

      /// A machine-coupled governor rated differently from the system holds
      /// its reference on system base
      TestOutcome generatorCoupledSystemBase()
      {
        TestStatus success = true;

        // GENROU seeds Pm = 0.7 on the 100 MVA system. A 200 MVA turbine has
        // Pv = 0.35 and Pref = 0.0175 on component base, 0.035 on system base.
        auto legacy                         = govData({});
        legacy.parameters[Parameter::Trate] = 200.0;

        const auto reference  = runCoupled(legacy);
        success              *= (reference.status == 0) && isSteadyState(reference, 0.35, reference.y[PM], 0.035);

        auto with_pref                          = govData({{InitialValue::pref, RealT{0.035}}});
        with_pref.parameters[Parameter::Trate]  = 200.0;
        success                                *= (runCoupled(with_pref).status == 0);

        // The component-base value is now inconsistent and rejected
        auto component_pref                          = govData({{InitialValue::pref, RealT{0.0175}}});
        component_pref.parameters[Parameter::Trate]  = 200.0;
        success                                     *= (runCoupled(component_pref).status != 0);

        return success.report(__func__);
      }

      TestOutcome accessors()
      {
        TestStatus success = true;
        success.skipTest();

        return success.report(__func__);
      }

#ifdef GRIDKIT_ENABLE_ENZYME
      /**
       * A test case to verify Jacobian values
       */
      TestOutcome jacobian()
      {
        TestStatus success = true;

        using BusType      = PhasorDynamics::BusData<ScalarT, IdxT>::BusType;
        using GenrouDataT  = PhasorDynamics::GenrouData<ScalarT, IdxT>;
        using Parameter    = typename GenrouDataT::Parameters;
        using InitialValue = typename GenrouDataT::InitialValues;
        using Buses        = typename GenrouDataT::Buses;

        PhasorDynamics::BusData<ScalarT, IdxT> busdata;
        busdata.bus_id   = 0;
        busdata.bus_type = BusType::DEFAULT;

        busdata.initial_values[PhasorDynamics::BusInitialValues::Vr] = 1.0;
        busdata.initial_values[PhasorDynamics::BusInitialValues::Vi] = 0.0;

        PhasorDynamics::GenrouData<ScalarT, IdxT> gendata;
        gendata.buses[Buses::bus] = 0;

        gendata.parameters[Parameter::H]     = 3.;
        gendata.parameters[Parameter::D]     = 0.;
        gendata.parameters[Parameter::Ra]    = 0.;
        gendata.parameters[Parameter::Tdop]  = 7.;
        gendata.parameters[Parameter::Tdopp] = .04;
        gendata.parameters[Parameter::Tqopp] = .05;
        gendata.parameters[Parameter::Tqop]  = .75;
        gendata.parameters[Parameter::Xd]    = 2.1;
        gendata.parameters[Parameter::Xdp]   = 0.2;
        gendata.parameters[Parameter::Xdpp]  = 0.18;
        gendata.parameters[Parameter::Xq]    = 0.5;
        gendata.parameters[Parameter::Xqp]   = 0.5;
        gendata.parameters[Parameter::Xqpp]  = 0.18;
        gendata.parameters[Parameter::Xl]    = 0.15;
        gendata.parameters[Parameter::S10]   = 0.;
        gendata.parameters[Parameter::S12]   = 0.;

        // Terminal current of 1 + j0.05013 p.u. at the 1 + j0 bus
        gendata.initial_values[InitialValue::ir] = 1.;
        gendata.initial_values[InitialValue::ii] = -0.05013;

        /// Jacobian via DependencyTracking
        std::vector<DependencyTracking::Variable::DependencyMap> dependency_tracking_jacobian = DependencyTrackingJacobian(busdata, gendata);

        /// Jacobian via Enzyme
        std::vector<DependencyTracking::Variable::DependencyMap> enzyme_jacobian = EnzymeJacobian(busdata, gendata);

        /// Compare DependencyTracking dependencies to Enzyme's
        auto tol = 10 * std::numeric_limits<RealT>::epsilon();
        for (size_t i = 0; i < dependency_tracking_jacobian.size(); ++i)
        {
          success *= (GridKit::Testing::isEqual(dependency_tracking_jacobian[i], enzyme_jacobian[i], tol));
        }
        return success.report(__func__);
      }

    private:
      std::vector<DependencyTracking::Variable::DependencyMap> DependencyTrackingJacobian(
          PhasorDynamics::BusData<ScalarT, IdxT>    busdata,
          PhasorDynamics::GenrouData<ScalarT, IdxT> gendata)
      {
        PhasorDynamics::Bus<DependencyTracking::Variable, IdxT>             bus(busdata);
        PhasorDynamics::SignalNode<DependencyTracking::Variable, IdxT>      pmech;
        PhasorDynamics::SignalNode<DependencyTracking::Variable, IdxT>      omega;
        PhasorDynamics::Genrou<DependencyTracking::Variable, IdxT>          gen(&bus, gendata);
        // Create governor to be tested
        PhasorDynamics::Governor::Tgov1<DependencyTracking::Variable, IdxT> gov(PhasorDynamics::Governor::Tgov1Data<RealT, IdxT>{});
        gen.getPorts().in.template port<PhasorDynamics::GenrouSignalInputs::pmech>().connect(&pmech);
        gen.getPorts().out.template port<PhasorDynamics::GenrouSignalOutputs::speed>().connect(&omega);
        gov.getPorts().out.template port<PhasorDynamics::Governor::Tgov1SignalOutputs::pmech>().connect(&pmech);
        gov.getPorts().in.template port<PhasorDynamics::Governor::Tgov1SignalInputs::speed>().connect(&omega);

        bus.allocate();
        gov.allocate();
        gen.allocate();

        gen.setVariableIndex(1, gov.size()); // Reset omega index

        bus.initialize();
        gen.initialize();
        gov.initialize();

        gov.updateTime(0.0, 1.0); // Set alpha to 1.0 to verify d/dy' term

        bus.evaluateResidual();
        gen.evaluateResidual();
        gov.evaluateResidual();

        gov.evaluateJacobian();
        auto* model_jacobian = gov.getCsrJacobian();
        auto& output_stream  = Log::misc();
        output_stream << "Sparse Csr Matrix: Tgov1 DependencyTracking Jacobian\n";
        model_jacobian->print(output_stream);

        return GridKit::Testing::MapFromCsr(model_jacobian);
      }

      std::vector<DependencyTracking::Variable::DependencyMap> EnzymeJacobian(
          PhasorDynamics::BusData<ScalarT, IdxT>    busdata,
          PhasorDynamics::GenrouData<ScalarT, IdxT> gendata)
      {
        PhasorDynamics::Bus<ScalarT, IdxT>             bus(busdata);
        PhasorDynamics::SignalNode<ScalarT, IdxT>      pmech;
        PhasorDynamics::SignalNode<ScalarT, IdxT>      omega;
        PhasorDynamics::Genrou<ScalarT, IdxT>          gen(&bus, gendata);
        // Create governor to be tested
        PhasorDynamics::Governor::Tgov1<ScalarT, IdxT> gov(PhasorDynamics::Governor::Tgov1Data<RealT, IdxT>{});
        gen.getPorts().in.template port<PhasorDynamics::GenrouSignalInputs::pmech>().connect(&pmech);
        gen.getPorts().out.template port<PhasorDynamics::GenrouSignalOutputs::speed>().connect(&omega);
        gov.getPorts().out.template port<PhasorDynamics::Governor::Tgov1SignalOutputs::pmech>().connect(&pmech);
        gov.getPorts().in.template port<PhasorDynamics::Governor::Tgov1SignalInputs::speed>().connect(&omega);

        bus.allocate();
        gov.allocate();
        gen.allocate();

        gen.setVariableIndex(1, gov.size()); // Reset omega index

        bus.initialize();
        gen.initialize();
        gov.initialize();

        gov.updateTime(0.0, 1.0); // Set alpha to 1.0 to verify d/dy' term

        bus.evaluateResidual();
        gen.evaluateResidual();
        gov.evaluateResidual();

        gov.setSignalIndices();
        gov.evaluateJacobian();
        gov.constructCsr();
        auto* model_jacobian = gov.getCsrJacobian();
        auto& output_stream  = Log::misc();
        output_stream << "Sparse Csr Matrix: Tgov1 Enzyme Jacobian\n";
        model_jacobian->print(output_stream);

        return GridKit::Testing::MapFromCsr(model_jacobian);
      }
#endif

    private:
      using Tgov1DataT   = PhasorDynamics::Governor::Tgov1Data<RealT, IdxT>;
      using Parameter    = typename Tgov1DataT::Parameters;
      using InitialValue = typename Tgov1DataT::InitialValues;

      static constexpr size_t PTX = 0;
      static constexpr size_t PV  = 1;
      static constexpr size_t PM  = 2;

      /// Outcome of initializing one governor
      struct InitResult
      {
        int                status{1};
        std::vector<RealT> y;
        std::vector<RealT> f;
        RealT              pref{0};
        RealT              pref_source{0};
      };

      static Tgov1DataT govData(std::initializer_list<std::pair<const InitialValue, RealT>> values)
      {
        Tgov1DataT data;
        data.parameters[Parameter::Trate] = 100.0;
        data.parameters[Parameter::R]     = 0.05;
        for (const auto& [key, value] : values)
        {
          data.initial_values[key] = value;
        }
        return data;
      }

      /// Component-to-system base ratio Trate / S_sys of a governor
      static RealT baseRatio(const Tgov1DataT& data, RealT va_system_base)
      {
        const auto  it    = data.parameters.find(Parameter::Trate);
        const RealT trate = (it == data.parameters.end()) ? 100.0 : std::get<RealT>(it->second);
        return trate * 1.0e6 / va_system_base;
      }

      /// Record the initialized state and residual, then recover the reference
      /// the governor holds from its valve residual at a probe valve position.
      ///
      /// With the default limits [0, 1] and T1 = 0.5, Pv = 0.5 is inside the
      /// limits, so f_v = (-0.5 + (Pref_c - omega) / R) / T1, where Pref_c is
      /// the reference on component base. The result holds it on system base.
      template <typename GovT>
      static void collect(GovT& gov, InitResult& result, RealT omega, RealT base_ratio)
      {
        const RealT R  = 0.05;
        const RealT T1 = 0.5;

        gov.evaluateResidual();

        auto*       y = gov.y().getData();
        const auto* f = gov.getResidual().getData();
        for (IdxT i = 0; i < gov.size(); ++i)
        {
          result.y.push_back(static_cast<RealT>(y[i]));
          result.f.push_back(static_cast<RealT>(f[i]));
        }

        const ScalarT pv = y[PV];
        y[PV]            = 0.5;
        gov.y().setDataUpdated();
        gov.evaluateResidual();
        result.pref = base_ratio * (omega + R * (T1 * static_cast<RealT>(gov.getResidual().getData()[PV]) + 0.5));

        y[PV] = pv;
        gov.y().setDataUpdated();
        gov.evaluateResidual();
      }

      /// Initialize a governor with no machine, an optional speed source and an
      /// optional pref source
      static InitResult runStandalone(const Tgov1DataT&    data,
                                      std::optional<RealT> omega          = std::nullopt,
                                      std::optional<RealT> pref_source    = std::nullopt,
                                      RealT                va_system_base = 100.0e6,
                                      std::optional<RealT> machine_pmech  = std::nullopt,
                                      int                  passes         = 1)
      {
        using namespace PhasorDynamics;
        using namespace PhasorDynamics::Governor;

        InitResult result;

        SignalNode<ScalarT, IdxT> pmech_node;
        SignalNode<ScalarT, IdxT> speed_node;
        SignalNode<ScalarT, IdxT> pref_node;

        ScalarT speed_value = omega.value_or(0.0);
        ScalarT pref_value  = pref_source.value_or(0.0);
        IdxT    speed_index = 0;
        IdxT    pref_index  = 0;

        Tgov1<ScalarT, IdxT> gov(data);
        gov.setSystemBase(60.0, va_system_base);
        gov.getPorts().out.template port<Tgov1SignalOutputs::pmech>().connect(&pmech_node);

        if (omega)
        {
          speed_node.link(&speed_value, &speed_index);
          gov.getPorts().in.template port<Tgov1SignalInputs::speed>().connect(&speed_node);
        }

        if (pref_source)
        {
          pref_node.link(&pref_value, &pref_index);
          gov.getPorts().in.template port<Tgov1SignalInputs::pref>().connect(&pref_node);
        }

        gov.allocate();

        result.status = 0;
        for (int pass = 0; pass < passes; ++pass)
        {
          // A machine sharing the pmech signal writes it before TGOV1 initializes
          if (machine_pmech)
          {
            gov.y().getData()[PM] = *machine_pmech;
          }
          result.status += gov.initialize();
        }

        if (result.status == 0)
        {
          collect(gov, result, omega.value_or(0.0), baseRatio(data, va_system_base));
        }
        result.pref_source = static_cast<RealT>(pref_value);

        return result;
      }

      /// Initialize a governor coupled to a GENROU that seeds pmech
      static InitResult runCoupled(const Tgov1DataT& govdata, bool governor_first = false, int passes = 1)
      {
        using namespace PhasorDynamics;
        using namespace PhasorDynamics::Governor;
        using BusType         = typename BusData<ScalarT, IdxT>::BusType;
        using GenParameter    = typename GenrouData<ScalarT, IdxT>::Parameters;
        using GenInitialValue = typename GenrouData<ScalarT, IdxT>::InitialValues;
        using GenBuses        = typename GenrouData<ScalarT, IdxT>::Buses;

        InitResult result;

        BusData<ScalarT, IdxT> busdata;
        busdata.bus_id   = 0;
        busdata.bus_type = BusType::DEFAULT;

        busdata.initial_values[BusInitialValues::Vr] = 1.0;
        busdata.initial_values[BusInitialValues::Vi] = 0.0;

        GenrouData<ScalarT, IdxT> gendata;
        gendata.buses[GenBuses::bus] = 0;

        gendata.parameters[GenParameter::H]     = 3.;
        gendata.parameters[GenParameter::Tdop]  = 7.;
        gendata.parameters[GenParameter::Tdopp] = .04;
        gendata.parameters[GenParameter::Tqopp] = .05;
        gendata.parameters[GenParameter::Tqop]  = .75;
        gendata.parameters[GenParameter::Xd]    = 2.1;
        gendata.parameters[GenParameter::Xdp]   = 0.2;
        gendata.parameters[GenParameter::Xdpp]  = 0.18;
        gendata.parameters[GenParameter::Xq]    = 0.5;
        gendata.parameters[GenParameter::Xqp]   = 0.5;
        gendata.parameters[GenParameter::Xqpp]  = 0.18;
        gendata.parameters[GenParameter::Xl]    = 0.15;

        // 0.7 + j0.05 p.u. at the 1 + j0 bus keeps the valve inside its limits
        gendata.initial_values[GenInitialValue::ir] = 0.7;
        gendata.initial_values[GenInitialValue::ii] = -0.05;

        Bus<ScalarT, IdxT>        bus(busdata);
        SignalNode<ScalarT, IdxT> pmech;
        SignalNode<ScalarT, IdxT> omega;
        Genrou<ScalarT, IdxT>     gen(&bus, gendata);
        Tgov1<ScalarT, IdxT>      gov(govdata);
        gen.getPorts().in.template port<GenrouSignalInputs::pmech>().connect(&pmech);
        gen.getPorts().out.template port<GenrouSignalOutputs::speed>().connect(&omega);
        gov.getPorts().out.template port<Tgov1SignalOutputs::pmech>().connect(&pmech);
        gov.getPorts().in.template port<Tgov1SignalInputs::speed>().connect(&omega);

        bus.allocate();
        gov.allocate();
        gen.allocate();

        result.status = 0;
        for (int pass = 0; pass < passes; ++pass)
        {
          result.status += bus.initialize();
          if (governor_first)
          {
            result.status += gov.initialize();
            result.status += gen.initialize();
          }
          else
          {
            result.status += gen.initialize();
            result.status += gov.initialize();
          }
        }

        if (result.status == 0)
        {
          bus.evaluateResidual();
          gen.evaluateResidual();
          collect(gov, result, static_cast<RealT>(omega.read()), baseRatio(govdata, 100.0e6));

          // The machine must also be at steady state with the shared pmech
          gen.evaluateResidual();
          const auto* fg = gen.getResidual().getData();
          for (IdxT i = 0; i < gen.size(); ++i)
          {
            if (std::abs(static_cast<RealT>(fg[i])) > 1.0e-12)
            {
              std::cout << "Genrou residual " << i << " = " << fg[i] << "\n";
              result.status = 1;
            }
          }
        }

        return result;
      }

      /// Check the initialized values and that every residual is zero
      static bool isSteadyState(const InitResult& r, RealT pv, RealT pmech, RealT pref)
      {
        const RealT tol = 100 * std::numeric_limits<RealT>::epsilon();

        bool ok = r.y.size() == 3 && r.f.size() == 3;
        if (!ok)
        {
          return false;
        }

        ok = ok && isEqual(r.y[PTX], pv, tol);
        ok = ok && isEqual(r.y[PV], pv, tol);
        ok = ok && isEqual(r.y[PM], pmech, tol);
        ok = ok && isEqual(r.pref, pref, tol);
        for (const auto value : r.f)
        {
          ok = ok && std::abs(value) <= tol;
        }

        if (!ok)
        {
          std::cout << "Tgov1 state: Pt=" << r.y[PTX] << " Pv=" << r.y[PV] << " Pm=" << r.y[PM]
                    << " Pref=" << r.pref << " f=[" << r.f[0] << ", " << r.f[1] << ", " << r.f[2]
                    << "], expected Pv=" << pv << " Pm=" << pmech << " Pref=" << pref << "\n";
        }
        return ok;
      }
    }; // class GovernorTgov1Tests

  } // namespace Testing
} // namespace GridKit
