#pragma once

#include <array>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <GridKit/AutomaticDifferentiation/DependencyTracking/Variable.hpp>
#include <GridKit/Definitions.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/Bus.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/SCRX/Scrx.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/SCRX/ScrxData.hpp>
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
    class ExciterScrxTests
    {
    public:
      using ScalarT = scalar_type;
      using IdxT    = index_type;
      using RealT   = typename PhasorDynamics::Component<ScalarT, IdxT>::RealT;

      // The limited gain rests at most 4 epsilon from zero, at Efdmax.
      static constexpr RealT kTol = 8.0 * std::numeric_limits<RealT>::epsilon();

      ExciterScrxTests()  = default;
      ~ExciterScrxTests() = default;

      /// Rejected parameters, buses and signals.
      TestOutcome validation()
      {
        TestStatus success = true;

        const auto previous_verbosity = Log::verbosity();
        // Suppress expected errors from the invalid cases below.
        // Use EVERYTHING to inspect those diagnostics.
        Log::setVerbosity(Log::Verbosity::NONE);

        Fixture<ScalarT> valid(makeData());
        success *= (valid.initialize() == 0);
        success *= valid.scrx.verify().passed();

        const std::array<std::pair<Params, RealT>, 4> invalid_values{{
            {Params::Tb, 0.0}, // Ta is nonzero
            {Params::K, 0.0},
            {Params::Efdmin, 4.0},
            {Params::Cswitch, 0.5},
        }};
        for (const auto& [parameter, value] : invalid_values)
        {
          auto data                  = makeData();
          data.parameters[parameter] = value;
          Fixture<ScalarT> invalid(data);
          success *= (invalid.initialize() != 0);
        }

        for (const auto parameter : {Params::Ta, Params::Tb, Params::Te})
        {
          auto data                  = makeData();
          data.parameters[parameter] = -0.5;
          bool rejected              = false;
          try
          {
            ScrxT invalid(data);
          }
          catch (const std::invalid_argument&)
          {
            rejected = true;
          }
          success *= rejected;
        }

        // Neither the bus nor the required efd output is connected.
        ScrxT unconnected(makeData());
        success *= !unconnected.verify().passed();

        for (auto input : Utilities::enum_values<External>())
        {
          Signals::SignalConnector<ScalarT, IdxT> unlinked_node;
          Fixture<ScalarT>                        unlinked(makeData());
          unlinked.scrx.getPorts().in[input].connect(&unlinked_node);
          success *= (unlinked.initialize() != 0);
        }

        Log::setVerbosity(previous_verbosity);
        return success.report(__func__);
      }

      /// Both sources start at rest from their own field voltage and reference.
      TestOutcome initialization()
      {
        TestStatus success = true;

        Fixture<ScalarT> bus_fed(makeData());
        success *= (bus_fed.initialize() == 0);
        success *= (bus_fed.scrx.tagDifferentiable() == 0);
        bus_fed.scrx.gather();
        success *= (bus_fed.scrx.evaluateResidual() == 0);
        success *= rowsMatch(bus_fed.scrx.y(),
                             {{Internal::XLL, 0.25},
                              {Internal::EFDP, 2.0},
                              {Internal::EV, 0.25},
                              {Internal::VLL, 0.25},
                              {Internal::MSRC, 1.25}},
                             "bus-fed state");
        success *= isEqual(bus_fed.scrx.getCouplingResidual().getData()[0], 2.5, kTol);
        success *= atRest(bus_fed.scrx, "bus-fed");
        success *= monitorsMatch(bus_fed.scrx, {2.5, 2.0, 0.25, 1.25});

        for (auto variable : Utilities::enum_values<Internal>())
        {
          const bool differential = variable == Internal::XLL || variable == Internal::EFDP;

          success *= (bus_fed.scrx.tag()[static_cast<size_t>(variable)] == differential);
        }

        // The state gives all connected inputs, including the voltage reference.
        auto data                          = makeData();
        data.parameters[Params::Cswitch]   = 1.0;
        data.initial_values[Initial::ec]   = 1.5;
        data.initial_values[Initial::et]   = 0.5;
        data.initial_values[Initial::vref] = 1.875;
        data.initial_values[Initial::vuel] = 0.25;
        data.initial_values[Initial::vs]   = 0.125;
        data.initial_values[Initial::voel] = -0.5;
        data.initial_values[Initial::efd]  = 2.0;
        Fixture<ScalarT> solid_fed(data);
        solid_fed.connectInputs();
        success *= (solid_fed.initialize() == 0);
        solid_fed.scrx.gather();
        success *= (solid_fed.scrx.evaluateResidual() == 0);
        success *= rowsMatch(solid_fed.scrx.y(),
                             {{Internal::EFDP, 2.0}, {Internal::MSRC, 1.0}},
                             "solid-fed state");
        success *= isEqual(solid_fed.input(External::vref), 1.875, kTol);
        success *= atRest(solid_fed.scrx, "solid-fed");

        return success.report(__func__);
      }

      /// Operating points without a steady state are rejected.
      TestOutcome initializationDomain()
      {
        TestStatus success = true;

        const auto previous_verbosity = Log::verbosity();
        // Suppress expected errors from the rejected operating points below.
        // Use EVERYTHING to inspect those diagnostics.
        Log::setVerbosity(Log::Verbosity::NONE);

        for (const RealT efd : {-6.0, 6.0})
        {
          Fixture<ScalarT> outside(makeData(efd));
          success *= (outside.initialize() != 0);
        }

        auto zero                        = makeData();
        zero.initial_values[Initial::et] = 0.0;
        Fixture<ScalarT> no_source(zero);
        no_source.connectInputs();
        success *= (no_source.initialize() != 0);

        Log::setVerbosity(previous_verbosity);
        return success.report(__func__);
      }

      /// Every residual row off equilibrium.
      TestOutcome residualEquations()
      {
        TestStatus success = true;

        auto data                        = makeData(2.0);
        data.initial_values[Initial::et] = 1.0;
        Fixture<ScalarT> fixture(data);
        fixture.connectInputs();
        fixture.input(External::et) = 1.0;

        success *= (fixture.initialize() == 0);
        setOffEquilibrium(fixture);
        fixture.scrx.gather();
        success *= (fixture.scrx.evaluateResidual() == 0);
        success *= rowsMatch(fixture.scrx.getResidual(),
                             {{Internal::XLL, -0.25},
                              {Internal::EFDP, 0.875},
                              {Internal::EV, -0.125},
                              {Internal::VLL, 0.5},
                              {Internal::MSRC, 0.75}},
                             "off-equilibrium residual");
        success *= isEqual(fixture.scrx.getCouplingResidual().getData()[0], 0.5, kTol);

        return success.report(__func__);
      }

      /// The lag stops at its limits and returns from them.
      TestOutcome excitationLimits()
      {
        TestStatus success = true;

        Fixture<ScalarT> fixture(makeData());
        success *= (fixture.initialize() == 0);

        struct LimitCase
        {
          const char* label;
          RealT       efdp;
          RealT       vll;
          RealT       rate;
        };

        const std::array<LimitCase, 4> limit_cases{{
            {"driven above Efdmax", 5.0, 1.0, 0.0},
            {"returning from Efdmax", 5.0, 0.0, -5.0},
            {"driven below Efdmin", -5.0, -1.0, 0.0},
            {"returning from Efdmin", -5.0, 0.0, 5.0},
        }};
        for (const auto& limit_case : limit_cases)
        {
          setRows(fixture.scrx.y(), {{Internal::EFDP, limit_case.efdp}, {Internal::VLL, limit_case.vll}});
          fixture.scrx.gather();
          success *= (fixture.scrx.evaluateResidual() == 0);
          success *= rowsMatch(fixture.scrx.getResidual(), {{Internal::EFDP, limit_case.rate}}, limit_case.label);
        }

        return success.report(__func__);
      }

      /// Zero time constants leave a gain between the limits.
      TestOutcome zeroTimeConstants()
      {
        TestStatus success = true;

        auto data                   = makeData();
        data.parameters[Params::Ta] = 0.0;
        data.parameters[Params::Tb] = 0.0;
        data.parameters[Params::Te] = 0.0;

        // Rest at, and between, the limits of 4 times the bus voltage.
        for (const RealT efd : {-5.0, 2.5, 5.0})
        {
          data.initial_values[Initial::efd]  = efd;
          // At a limit put the gain beyond the smooth clamp transition.
          data.initial_values[Initial::vref] = efd < 0.0 ? 0.5 : (efd == 2.5 ? 1.5 : 2.0);
          Fixture<ScalarT> fixture(data);
          success *= (fixture.initialize() == 0);
          success *= (fixture.scrx.tagDifferentiable() == 0);
          fixture.scrx.gather();
          success *= (fixture.scrx.evaluateResidual() == 0);
          success *= atRest(fixture.scrx, "zero time constants");
          for (const bool differential : fixture.scrx.tag())
          {
            success *= !differential;
          }
        }

        Fixture<ScalarT> fixture(data);
        success *= (fixture.initialize() == 0);
        for (const auto& [vll, output] : {std::pair{-1.0, -4.0}, std::pair{0.25, 2.0}, std::pair{1.0, 4.0}})
        {
          setRows(fixture.scrx.y(), {{Internal::EFDP, 0.0}, {Internal::VLL, vll}});
          fixture.scrx.gather();
          success *= (fixture.scrx.evaluateResidual() == 0);
          success *= rowsMatch(fixture.scrx.getResidual(), {{Internal::EFDP, output}}, "limited gain");
        }

        return success.report(__func__);
      }

#ifdef GRIDKIT_ENABLE_ENZYME
      /// Enzyme and dependency tracking agree for both sources, with and
      /// without the exciter lag, on bus and signal inputs.
      TestOutcome jacobian()
      {
        TestStatus success = true;

        for (const RealT source : {0.0, 1.0})
        {
          for (const RealT lag : {0.0, 0.5})
          {
            for (const bool connected : {false, true})
            {
              auto data                        = makeData();
              data.parameters[Params::Cswitch] = source;
              data.parameters[Params::Te]      = lag;

              const auto expected = dependencyTrackingJacobian(data, connected, success);
              const auto actual   = enzymeJacobian(data, connected, success);

              success *= (expected.size() == actual.size());
              for (size_t row = 0; row < expected.size(); ++row)
              {
                success *= isEqual(expected[row], actual[row], kTol);
              }
            }
          }
        }

        return success.report(__func__);
      }
#endif

    private:
      using ScrxT    = PhasorDynamics::Exciter::Scrx<ScalarT, IdxT>;
      using Data     = PhasorDynamics::Exciter::ScrxData<RealT, IdxT>;
      using Params   = typename Data::Parameters;
      using Internal = PhasorDynamics::Exciter::ScrxInternalVariables;
      using External = typename Data::SignalInputs;
      using Initial  = typename Data::InitialValues;
      using Rows     = std::vector<std::pair<Internal, RealT>>;

      /// SCRX with its terminal bus of magnitude 1.25 and its signal connectors.
      template <typename T>
      class Fixture
      {
      private:
        static constexpr size_t INPUTS = Utilities::enum_size<External>();

        std::array<T, INPUTS>                                 input_values_{};
        std::array<IdxT, INPUTS>                              input_indices_{};
        std::array<Signals::SignalConnector<T, IdxT>, INPUTS> input_nodes_{};
        Signals::SignalConnector<T, IdxT>                     efd_node_;

      public:
        PhasorDynamics::Bus<T, IdxT>           bus;
        PhasorDynamics::Exciter::Scrx<T, IdxT> scrx;

        explicit Fixture(const Data& data)
          : bus(static_cast<T>(0.75), static_cast<T>(1.0)),
            scrx(data)
        {
          for (auto port : Utilities::enum_values<External>())
          {
            const auto key = Utilities::enum_cast<Initial>(Utilities::enum_name(port)).value();
            input(port)    = static_cast<T>(std::get<RealT>(data.initial_values.at(key)));
          }
          scrx.getBusPorts().template get<Data::Buses::bus>().connect(&bus);
          scrx.getPorts().out.template get<Data::SignalOutputs::efd>().connect(&efd_node_);
        }

        Fixture(const Fixture&)            = delete;
        Fixture& operator=(const Fixture&) = delete;

        /// Connect every signal input, numbered after the exciter and bus.
        void connectInputs()
        {
          for (auto port : Utilities::enum_values<External>())
          {
            const auto i      = static_cast<size_t>(port);
            input_indices_[i] = scrx.size() + bus.size() + static_cast<IdxT>(i);
            input_nodes_[i].link(&input_values_[i], &input_indices_[i]);
            scrx.getPorts().in[port].connect(&input_nodes_[i]);
          }
        }

        int initialize()
        {
          bus.allocate();
          bus.initialize();
          scrx.allocate();
          return scrx.initialize();
        }

        T& input(External port)
        {
          return input_values_[static_cast<size_t>(port)];
        }

        IdxT inputIndex(External port) const
        {
          return input_indices_[static_cast<size_t>(port)];
        }
      };

      static Data makeData(RealT efd = 2.5)
      {
        Data data;
        data.device_class          = "Scrx";
        data.disambiguation_string = "scrx_test";
        for (auto variable : Utilities::enum_values<typename Data::MonitorableVariables>())
        {
          data.monitored_variables.insert(variable);
        }
        data.parameters[Params::Ta]        = 0.25;
        data.parameters[Params::Tb]        = 0.5;
        data.parameters[Params::K]         = 8.0;
        data.parameters[Params::Te]        = 0.5;
        data.parameters[Params::Efdmax]    = 4.0;
        data.parameters[Params::Efdmin]    = -4.0;
        data.parameters[Params::Cswitch]   = 0.0;
        data.initial_values[Initial::efd]  = efd;
        data.initial_values[Initial::ec]   = 1.25;
        data.initial_values[Initial::et]   = 1.25;
        data.initial_values[Initial::vref] = 1.25 + efd / 10.0;
        data.initial_values[Initial::vuel] = 0.0;
        data.initial_values[Initial::vs]   = 0.0;
        data.initial_values[Initial::voel] = 0.0;
        return data;
      }

      template <typename VectorT>
      static void setRows(VectorT& vector, const Rows& rows)
      {
        auto* values = vector.getData();
        for (const auto& [variable, value] : rows)
        {
          values[static_cast<size_t>(variable)] = value;
        }
        vector.setDataUpdated();
      }

      template <typename T>
      static void setOffEquilibrium(Fixture<T>& fixture)
      {
        fixture.input(External::ec)   = 1.0;
        fixture.input(External::et)   = 1.25;
        fixture.input(External::vref) = 1.5;
        fixture.input(External::vuel) = 0.25;
        fixture.input(External::vs)   = 0.125;
        fixture.input(External::voel) = -0.25;
        setRows(fixture.scrx.y(),
                {{Internal::XLL, 0.5},
                 {Internal::EFDP, 1.0},
                 {Internal::EV, 0.75},
                 {Internal::VLL, 0.25},
                 {Internal::MSRC, 0.5}});
        setRows(fixture.scrx.yp(), {{Internal::XLL, 1.0}, {Internal::EFDP, 0.25}});
      }

      template <typename VectorT>
      static bool rowsMatch(const VectorT& vector, const Rows& rows, const char* label)
      {
        bool        success = true;
        const auto* values  = vector.getData();
        for (const auto& [variable, expected] : rows)
        {
          const auto actual = values[static_cast<size_t>(variable)];
          if (!isEqual(actual, expected, kTol))
          {
            std::cout << "SCRX " << label << ' ' << Utilities::enum_name(variable)
                      << ": " << actual << " != " << expected << '\n';
            success = false;
          }
        }
        return success;
      }

      static bool atRest(ScrxT& scrx, const char* label)
      {
        Rows zeros;
        for (auto variable : Utilities::enum_values<Internal>())
        {
          zeros.emplace_back(variable, 0.0);
        }
        return rowsMatch(scrx.getResidual(), zeros, label) && rowsMatch(scrx.yp(), zeros, label);
      }

      static bool monitorsMatch(const ScrxT& scrx, const std::vector<RealT>& expected)
      {
        RealT                                     time = 0.0;
        Model::VariableMonitorController<ScalarT> monitor(time);
        std::stringstream                         output;
        monitor.addMonitor(scrx.getMonitor());
        monitor.addSink({Model::VariableMonitorFormat::CSV}, output);
        monitor.start();
        monitor.print();
        monitor.stop();

        std::string header;
        std::string values;
        std::getline(output, header);
        std::getline(output, values);
        const auto monitored = Tokenizer<RealT>(values, ',')();

        bool success = header == "t,Scrx_scrx_test_efd,Scrx_scrx_test_efd_pre,Scrx_scrx_test_vll,Scrx_scrx_test_msrc"
                       && monitored.size() == expected.size() + 1;
        for (size_t i = 0; success && i < expected.size(); ++i)
        {
          success = isEqual(monitored[i + 1], expected[i], kTol);
        }
        return success;
      }

#ifdef GRIDKIT_ENABLE_ENZYME
      using DependencyMap = DependencyTracking::Variable::DependencyMap;

      template <typename T>
      static void prepareJacobian(Fixture<T>& fixture, bool connected, TestStatus& success)
      {
        if (connected)
        {
          fixture.connectInputs();
          fixture.input(External::et) = 1.0;
        }
        success *= (fixture.initialize() == 0);
        setOffEquilibrium(fixture);
        fixture.scrx.updateTime(0.0, 1.0);
      }

      static std::vector<DependencyMap> dependencyTrackingJacobian(const Data& data,
                                                                   bool        connected,
                                                                   TestStatus& success)
      {
        Fixture<DependencyTracking::Variable> fixture(data);
        prepareJacobian(fixture, connected, success);

        const auto size = static_cast<size_t>(fixture.scrx.size());
        for (size_t i = 0; i < size; ++i)
        {
          fixture.scrx.y().getData()[i].setVariableNumber(2 * i);
          fixture.scrx.yp().getData()[i].setVariableNumber(2 * i + 1);
        }
        for (size_t i = 0; i < static_cast<size_t>(fixture.bus.size()); ++i)
        {
          fixture.bus.y().getData()[i].setVariableNumber(2 * (size + i));
        }
        if (connected)
        {
          for (auto port : Utilities::enum_values<External>())
          {
            fixture.input(port).setVariableNumber(2 * fixture.inputIndex(port));
          }
        }

        fixture.scrx.gather();
        success *= (fixture.scrx.evaluateResidual() == 0);
        success *= (fixture.scrx.evaluateJacobian() == 0);
        return MapFromCsr(fixture.scrx.getCsrJacobian());
      }

      static std::vector<DependencyMap> enzymeJacobian(const Data& data,
                                                       bool        connected,
                                                       TestStatus& success)
      {
        Fixture<ScalarT> fixture(data);
        prepareJacobian(fixture, connected, success);

        for (IdxT i = 0; i < fixture.bus.size(); ++i)
        {
          fixture.bus.setVariableIndex(i, fixture.scrx.size() + i);
        }
        success *= (fixture.scrx.setIndices() == 0);
        fixture.scrx.gather();
        success *= (fixture.scrx.evaluateResidual() == 0);
        success *= (fixture.scrx.evaluateJacobian() == 0);
        success *= (fixture.scrx.constructCsr() == 0);
        return MapFromCsr(fixture.scrx.getCsrJacobian());
      }
#endif
    };
  } // namespace Testing
} // namespace GridKit
