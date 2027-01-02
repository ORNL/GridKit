/**
 * @file SwitchTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Tests of the EMT ideal switch.
 */

#pragma once

#include <sstream>
#include <stdexcept>
#include <vector>

#include <GridKit/Model/EMT/Component/Switch/SwitchData.hpp>

#include "TestHelpers.hpp"

namespace GridKit
{
  namespace Testing
  {
    class SwitchTests
    {
      using SwitchDataT = EMT::SwitchData<double, size_t>;

    public:
      /// Each documented condition on the parameters, the bus ports and the command is enforced.
      TestOutcome validation()
      {
        TestStatus success = true;

        const auto contact  = makeSwitchData(2);
        success            *= !rejects(makeSwitchSystem(2, contact));
        auto invalid        = makeSwitchSystem(2, contact);
        invalid.bus[1]      = makeBusData(2, 1);
        success            *= rejects(invalid);
        success            *= rejects(makeSwitchSystem(2, makeSwitchData(0)));

        auto load                                               = makeLoadData("LD1", SHORT, 2);
        load.signal_outputs[EMT::LoadZSignalOutputs::i]         = 8;
        auto connected                                          = contact;
        connected.signal_inputs[EMT::SwitchSignalInputs::open]  = 8;
        success                                                *= !rejects(makeSwitchSystem(2, contact, {load}));
        success                                                *= rejects(makeSwitchSystem(2, connected, {load}));

        const auto zero = constant({0.0, 0.0});
        SystemT    system(makeSwitchSystem(2, contact));
        success *= throws<std::invalid_argument>([&]
                                                 { system.applyState(switchState(zero, zero, zero, constant({1.0}))); });
        return success.report(__func__);
      }

      /// An open phase carries no current, and a closed one has no voltage.
      TestOutcome operatingPoint()
      {
        TestStatus success = true;

        // Phase 1 is open and phase 2 is closed.
        const InitialValue v1{.omega = 4.0, .values = {{2.0, 1.0}, {1.0, -1.0}}};
        const InitialValue v2{.omega = 4.0, .values = {{0.5, 0.0}, {1.0, -1.0}}};
        const InitialValue i12{.omega = 4.0, .values = {{0.0, 0.0}, {0.5, 1.0}}};
        const auto         data = makeSwitchSystem(2, makeSwitchData(2));
        SystemT            system(data);
        system.applyState(switchState(v1, v2, i12, constant({1.0, 0.0})));
        success         *= system.allocate() == 0;
        auto* component  = system.getComponent("Switch_S1");
        success         *= system.getBus(1)->initialize() == 0;
        success         *= system.getBus(2)->initialize() == 0;
        success         *= component->initialize() == 0;
        success         *= matches("y", component->y(), {0.0, 0.5});
        success         *= matches("yp", component->yp(), {0.0, -4.0});
        success         *= system.evaluateResidual() == 0;
        success         *= matches("f", component->getResidual(), {0.0, 0.0});

        // Between short circuits, a current needs a closed switch.
        const auto zero                   = constant({0.0, 0.0});
        const auto current                = constant({1.0, -1.0});
        const auto source                 = makeLoadData("LD1", SHORT, 2);
        auto       sink                   = makeLoadData("LD2", SHORT, 2);
        sink.buses[EMT::LoadZBuses::bus]  = {2, {}};
        const auto loaded                 = makeSwitchSystem(2, makeSwitchData(2), {source, sink});
        auto       state                  = switchState(zero, zero, current, zero);
        state.devices["LD1"]["i"]         = current;
        state.devices["LD2"]["i"]         = constant({-1.0, 1.0});
        success                          *= initializes(loaded, state);
        state.devices["S1"]["open"]       = constant({0.0, 1.0});
        success                          *= !initializes(loaded, state);

        // A voltage needs an open one, also when it is zero at the initial time.
        const auto         v = constant({1.0, 0.0});
        const InitialValue sinusoid{.omega = 4.0, .values = {{0.0, 1.0}, {0.0, 0.0}}};
        success *= initializes(data, switchState(v, zero, zero, constant({1.0, 0.0})));
        success *= !initializes(data, switchState(v, zero, zero, zero));
        success *= !initializes(data, switchState(sinusoid, zero, zero, zero));

        // A command is the constant 0 or 1.
        const InitialValue phasor{.omega = 4.0, .values = {{1.0, 0.0}, {0.0, 0.0}}};
        success *= !initializes(data, switchState(zero, zero, zero, constant({0.5, 0.0})));
        success *= !initializes(data, switchState(zero, zero, zero, phasor));

        return success.report(__func__);
      }

      /// Every documented equation and the monitor, evaluated by hand at one state, and the derivatives.
      TestOutcome equations()
      {
        TestStatus success = true;

        const auto zero = constant({0.0, 0.0});
        SystemT    system(makeSwitchSystem(2, makeSwitchData(2)));
        system.applyState(switchState(zero, zero, zero, constant({1.0, 0.0})));
        Model::MonitorSpec selection;
        selection.monitors["Switch"]["S1"] = {"i12"};
        std::ostringstream output;
        success *= system.addMonitorSink(selection, output) == 0;
        success *= system.allocate() == 0;
        success *= system.initialize() == 0;

        auto& bus1 = *system.getBus(1);
        auto& bus2 = *system.getBus(2);
        auto& sw   = *system.getComponent("Switch_S1");
        assign(bus1.y(), {2.0, 3.0});
        assign(bus2.y(), {0.5, 1.0});
        assign(sw.y(), {0.25, -0.5});

        success *= system.evaluateResidual() == 0;
        success *= matches("bus 1", bus1.getResidual(), {-0.25, 0.5});
        success *= matches("bus 2", bus2.getResidual(), {0.25, -0.5});
        success *= matches("switch", sw.getResidual(), {0.25, -2.0});
        system.printMonitoredVariables();
        system.stopMonitor();
        success *= monitorsMatch(output, "t,Switch_S1_i12[1],Switch_S1_i12[2]", {0.0, 0.25, -0.5});
        success *= jacobianMatchesResidual(system);

        return success.report(__func__);
      }

      /// All variables are algebraic, and the tolerance of the current is on the base voltage of bus 1.
      TestOutcome solverSettings()
      {
        TestStatus success = true;

        auto data = makeSwitchSystem(1, makeSwitchData(1));

        data.bus[1].parameters[EMT::BusParameters::base_voltage_kv] = 4.0;
        SystemT system(data);
        success *= system.allocate() == 0;

        success *= system.tagDifferentiable() == 0;
        success *= system.tag() == std::vector<bool>{false, false, false};

        // 1 kV, 4 kV, and 1 MVA over 1 kV
        success *= system.setAbsoluteTolerance(0.001) == 0;
        success *= matches("bus 1", system.getBus(1)->absoluteTolerance(), {1.0});
        success *= matches("bus 2", system.getBus(2)->absoluteTolerance(), {4.0});
        success *= matches("switch", system.getComponent("Switch_S1")->absoluteTolerance(), {1.0});

        return success.report(__func__);
      }

      /// A phase told to open does so at the zero of its current, and a phase told to close does so at once.
      TestOutcome currentZero()
      {
        TestStatus success = true;

        const auto zero = constant({0.0, 0.0, 0.0});
        SystemT    system(makeSwitchSystem(3, makeSwitchData(3)));
        system.applyState(switchState(zero, zero, zero, zero));
        success         *= system.allocate() == 0;
        success         *= throws<std::logic_error>([&]
                                            { system.set("Switch_S1", "open", {1.0, 1.0, 1.0}); });
        success         *= system.initialize() == 0;
        auto* component  = system.getComponent("Switch_S1");

        const auto roots = [&system]
        {
          std::vector<double> values(system.sizeRoots());
          system.evaluateRoots(system.y().getData(), values.data());
          return values;
        };

        // v at bus 1 and bus 2, i12. The residual of a phase is 2 while it is closed, and its current when it is open.
        assign(system.getBus(1)->y(), {-1.0, -1.0, -1.0});
        assign(system.getBus(2)->y(), {1.0, 1.0, 1.0});
        assign(component->y(), {-0.25, 0.0, 0.5});
        success *= throws<std::invalid_argument>([&system]
                                                 { system.set("Switch_S1", "open", {1.0, 1.0, 0.5}); });
        success *= system.sizeRoots() == 0;

        // Phase 2 has no current.
        success *= !system.set("Switch_S1", "open", {1.0, 1.0, 1.0});
        success *= system.evaluateResidual() == 0;
        success *= matches("f", component->getResidual(), {2.0, 0.0, 2.0});
        success *= matches("roots", roots(), {-0.25, 0.5});

        // The current of phase 3 crosses zero.
        assign(component->y(), {-0.25, 0.0, 0.0});
        system.applyRoots({false, true});
        success *= system.evaluateResidual() == 0;
        success *= matches("i12", component->y(), {-0.25, 0.0, 0.0});
        success *= matches("f", component->getResidual(), {2.0, 0.0, 0.0});
        success *= matches("roots", roots(), {-0.25});

        // A phase that is told to close stops waiting. The voltages do not change until an open phase closes.
        success *= !system.set("Switch_S1", "open", {0.0, 1.0, 1.0});
        success *= system.sizeRoots() == 0;
        success *= system.set("Switch_S1", "open", {0.0, 0.0, 1.0});
        success *= system.evaluateResidual() == 0;
        success *= matches("f", component->getResidual(), {2.0, 2.0, 0.0});

        // The state gives the command again, and nothing waits.
        success *= !system.set("Switch_S1", "open", {1.0, 0.0, 1.0});
        success *= system.sizeRoots() == 1;
        success *= system.initialize() == 0;
        success *= system.sizeRoots() == 0;

        // Repeating a command leaves one root per phase. Two currents can reach zero together.
        assign(component->y(), {1.0, 1.0, -1.0});
        success *= !system.set("Switch_S1", "open", {1.0, 1.0, 1.0});
        success *= !system.set("Switch_S1", "open", {1.0, 1.0, 1.0});
        success *= system.sizeRoots() == 3;
        assign(component->y(), {0.0, 1.0, 0.0});
        system.applyRoots({true, false, true});
        success *= matches("roots", roots(), {1.0});
        success *= jacobianMatchesResidual(system);

        return success.report(__func__);
      }

    private:
      static SystemDataT makeSwitchSystem(size_t n, const SwitchDataT& contact, const std::vector<LoadZDataT>& loads = {})
      {
        auto data = makeSystemData(n, loads);
        data.bus.push_back(makeBusData(2, n));
        data.device.push_back(EMT::deviceData(EMT::SWITCH_MANIFEST, contact));
        return data;
      }

      static StateDataT switchState(const InitialValue& v1, const InitialValue& v2, const InitialValue& i12, const InitialValue& open)
      {
        auto state     = makeState(v1, {{"S1", {{"i12", i12}, {"open", open}}}});
        state.buses[2] = {v2};
        return state;
      }

      /// Short circuits of two phases, across which any current gives zero voltage
      static inline const VectorFitData SHORT{.D = {{0.0, 0.0}, {0.0, 0.0}}, .E = {}, .poles = {}, .residues = {}};

      static SwitchDataT makeSwitchData(size_t n)
      {
        SwitchDataT data;
        data.device_class          = "Switch";
        data.disambiguation_string = "S1";
        data.parameters            = {{EMT::SwitchParameters::num_phases, n}};
        data.buses                 = {{EMT::SwitchBuses::bus1, {1, {}}}, {EMT::SwitchBuses::bus2, {2, {}}}};
        return data;
      }
    };
  } // namespace Testing
} // namespace GridKit
