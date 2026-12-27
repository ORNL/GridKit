/**
 * @file SystemTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Tests of the EMT system, its buses, signals, monitors and input files.
 */

#pragma once

#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <numbers>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <variant>
#include <vector>

#include <nlohmann/json.hpp>

#include <GridKit/Model/EMT/Component/Source/VoltageSource/VoltageSourceData.hpp>
#include <GridKit/Model/EMT/ComponentRegistry.hpp>
#include <GridKit/Model/EMT/StateJSONParser.hpp>
#include <GridKit/Model/EMT/SystemModel.hpp>
#include <GridKit/Model/EMT/SystemModelDataJSONParser.hpp>
#include <GridKit/Testing/Tokenizer.hpp>

#include "PortModels.hpp"
#include "TestHelpers.hpp"
#include "VariableCapacitor.hpp"

namespace GridKit
{
  namespace Testing
  {
    class SystemTests
    {
      using json           = nlohmann::json;
      using TransferT      = Transconductance<double, size_t>;
      using CapacitorT     = EMT::VariableCapacitor<double, size_t>;
      using CapacitorDataT = CapacitorT::ModelDataT;
      using SignalInputs   = EMT::VariableCapacitorSignalInputs;
      using SignalOutputs  = EMT::VariableCapacitorSignalOutputs;

      /// Observe the time passed to the components during reinitialization.
      class TimedSystem : public SystemT
      {
      public:
        using SystemT::SystemT;

        void updateTime(double t, double a) override
        {
          time = t;
          SystemT::updateTime(t, a);
        }

        double time{0.0};
      };

    public:
      SystemTests()
      {
        auto& registry = EMT::ComponentRegistry<double, size_t>::instance();
        registry.add<CapacitorT>();
        registry.add<TransferT>();
        registry.add<Follower<double, size_t>>();
      }

      /// Each documented condition on the system, its buses and its names is enforced.
      TestOutcome validation()
      {
        TestStatus success = true;

        const auto data = withCapacitors(makeSystemData(1), {makeCapacitorData("C1", 1)});

        success *= !rejects(data);

        SystemT uninitialized(makeSystemData(1));
        success *= uninitialized.allocate() == 0;
        success *= uninitialized.initialize() != 0;

        auto invalid       = data;
        invalid.freq_base  = 0.0;
        success           *= rejects(invalid);

        invalid          = data;
        invalid.va_base  = 0.0;
        success         *= rejects(invalid);

        invalid = data;
        invalid.bus[0].parameters.erase(EMT::BusParameters::base_voltage_kv);
        success *= rejects(invalid);

        success *= rejects(makeSystemData(0));

        invalid = data;
        invalid.bus.push_back(invalid.bus[0]);
        success *= rejects(invalid);

        invalid = data;
        invalid.device.push_back(invalid.device[0]);
        success *= rejects(invalid);

        invalid                         = data;
        invalid.device[0].device_class  = "Unknown";
        success                        *= rejects(invalid);
        success                        *= throws<std::invalid_argument>([]
                                                 { EMT::ComponentRegistry<double, size_t>::instance().add<CapacitorT>(); });

        return success.report(__func__);
      }

      /// An inductance of 0.25 H and a capacitance of 0.25 F, which resonate at 4 rad/s, start in steady state.
      TestOutcome operatingPoint()
      {
        TestStatus success = true;

        const auto inductance  = makeLoadData("L1", makeImpedance(0.0, 0.25));
        const auto capacitance = makeLoadData("C1", makePoleImpedance(4.0, 0.0));
        const auto data        = makeSystemData(1, {inductance, capacitance});

        InitialValue v{.omega = 4.0, .values = {{1.0, -1.0}}};

        const std::map<std::string, DeviceStateT> currents{
            {"L1", {{"i", {.omega = 4.0, .values = {{1.0, 1.0}}}}}},
            {"C1", {{"i", {.omega = 4.0, .values = {{-1.0, -1.0}}}}}}};

        TimedSystem system(data);
        system.applyState(makeState(v, currents));
        success *= system.allocate() == 0;
        success *= system.initialize() == 0;
        success *= matches("f", system.getResidual(), {0.0, 0.0, 0.0, 0.0});

        // Initialization replaces the time and the variables.
        system.updateTime(1.0, 0.0);
        assign(system.y(), {2.0, 3.0, 4.0, 5.0});
        success               *= system.initialize() == 0;
        success               *= isEqual(system.time, 0.0);
        const auto& bus        = *system.getBus(1);
        const auto& inductor   = *system.getComponent("LoadZ_L1");
        const auto& capacitor  = *system.getComponent("LoadZ_C1");
        success               *= matches("v", bus.y(), {1.0});
        success               *= matches("dv", bus.yp(), {4.0});
        success               *= matches("i", inductor.y(), {1.0});
        success               *= matches("di", inductor.yp(), {-4.0});
        success               *= matches("i and q", capacitor.y(), {-1.0, -0.25});
        success               *= matches("di and dq", capacitor.yp(), {4.0, -1.0});

        // Frequencies can differ by roundoff when converting Hz to rad/s.
        v.omega  = std::nextafter(4.0, 5.0);
        success *= initializes(data, makeState(v, currents));

        // The voltage has the same value but not the same frequency.
        v.omega  = 2.0;
        success *= !initializes(data, makeState(v, currents));

        return success.report(__func__);
      }

      /// KCL constrains the rate only when all currents are differential.
      TestOutcome currentBalance()
      {
        TestStatus         success    = true;
        const auto         inductance = makeImpedance(0.0, 0.5);
        const auto         first      = makeLoadData("LD1", inductance);
        const auto         second     = makeLoadData("LD2", inductance);
        const auto         two        = makeSystemData(1, {first, second});
        const auto         zero       = constant({0.0});
        const DeviceStateT injected{{"i", constant({1.0})}};
        const DeviceStateT drawn{{"i", constant({-1.0})}};
        success *= initializes(two, makeState(zero, {{"LD1", injected}, {"LD2", drawn}}));
        success *= !initializes(makeSystemData(1, {first}), makeState(zero, {{"LD1", injected}}));

        // Both currents are zero and falling at 2 A/s.
        const InitialValue v{4.0, {{1.0, 0.0}}};
        const DeviceStateT falling{{"i", {4.0, {{0.0, 0.5}}}}};
        success *= !initializes(two, makeState(v, {{"LD1", falling}, {"LD2", falling}}));

        // A resistive current can balance the inductor with a different slope.
        const auto                                resistor = makeLoadData("LD2", makeImpedance(1.0));
        const auto                                mixed    = makeSystemData(1, {first, resistor});
        const InitialValue                        voltage{4.0, {{1.0, -2.0}}};
        const DeviceStateT                        inductor{{"i", {4.0, {{1.0, 0.5}}}}};
        const DeviceStateT                        resistive{{"i", {4.0, {{-1.0, 2.0}}}}};
        const std::map<std::string, DeviceStateT> currents{{"LD1", inductor}, {"LD2", resistive}};
        success *= initializes(mixed, makeState(voltage, currents));
        success *= !initializes(mixed, makeState(constant({1.0}), currents));

        const auto charging  = withCapacitors(makeSystemData(1, {first}), {makeCapacitorData("C1", 1)});
        success             *= initializes(charging, makeState(v, {{"LD1", falling}, {"C1", {{"x", constant({1.0})}}}}));

        // Roundoff counts relative to the terms of an equation, here 1e-7 of 1e9.
        const auto lag        = makeLoadData("LD1", makePoleImpedance(7.0, -7.0));
        const auto resistance = makeLoadData("LD2", makeImpedance(-1.0));
        const auto large      = makeSystemData(1, {lag, resistance});

        const DeviceStateT positive{{"i", constant({1.0e9})}};
        const DeviceStateT negative{{"i", constant({-1.0e9})}};
        success *= initializes(large,
                               makeState(constant({-1.0e9}),
                                         {{"LD1", positive}, {"LD2", negative}}));

        return success.report(__func__);
      }

      /// A sinusoidal source drives two unit capacitors in series.
      TestOutcome sinusoidalSource()
      {
        TestStatus success = true;
        using SourceDataT  = EMT::VoltageSourceData<double, size_t>;
        using Parameter    = SourceDataT::Parameters;
        SourceDataT source;
        source.disambiguation_string               = "VS";
        source.buses[EMT::VoltageSourceBuses::bus] = {1, {}};
        source.parameters                          = {{Parameter::num_phases, size_t{1}},
                                                      {Parameter::E, std::vector{std::numbers::sqrt2}},
                                                      {Parameter::phi, std::vector{0.5 * std::numbers::pi}},
                                                      {Parameter::omega, 4.0},
                                                      {Parameter::Y, makeImpedance(0.0, 1.0)}};
        auto data                                  = makeSystemData(1);
        data.device.push_back(EMT::deviceData(EMT::VOLTAGESOURCE_MANIFEST, source));
        SystemT system(withCapacitors(data, {makeCapacitorData("C", 1)}));

        // At t = 0, e' = -8 V/s and u' = v' = -4 V/s. KCL is -4 + 4 = 0 A.
        const InitialValue v{4.0, {{0.0, 1.0}}};
        const InitialValue i{4.0, {{-4.0, 0.0}}};
        system.applyState(makeState(v, {{"VS", {{"i", i}}}, {"C", {{"x", constant({1.0})}}}}));
        success *= system.allocate() == 0;
        success *= system.set("VariableCapacitor_C", "u", {1.0});
        success *= system.initialize() == 0;
        success *= matches("bus voltage derivative", system.getBus(1)->yp(), {-4.0});
        success *= matches("bus balance", system.getBus(1)->getResidual(), {0.0});
        return success.report(__func__);
      }

      /// A device connects to a bus, or to one phase of it.
      TestOutcome busPhases()
      {
        TestStatus success = true;

        auto load = makeLoadData("LD1", makeImpedance(2.0));

        load.buses[EMT::LoadZBuses::bus].phases = {3};

        SystemT system(makeSystemData(3, {load}));
        success *= system.allocate() == 0;

        auto& bus    = *system.getBus(1);
        auto& device = *system.getComponent("LoadZ_LD1");
        assign(bus.y(), {1.0, 2.0, 4.0});
        assign(device.y(), {-0.5});
        success *= system.evaluateResidual() == 0;
        success *= matches("balance", bus.getResidual(), {0.0, 0.0, -0.5});
        success *= matches("load", device.getResidual(), {-3.0});

        const auto v         = bus.getVariableIndex(2);
        const auto i         = device.getVariableIndex(0);
        const auto jacobian  = evaluateJacobian(system);
        success             *= isEqual(jacobian[v], {{i, 1.0}});
        success             *= isEqual(jacobian[i], {{v, -1.0}, {i, -2.0}});

        for (const size_t phase : std::vector<size_t>{0, 4})
        {
          load.buses[EMT::LoadZBuses::bus].phases = {phase};

          success *= rejects(makeSystemData(3, {load}));
        }
        load.buses[EMT::LoadZBuses::bus]  = {2, {}};
        success                          *= rejects(makeSystemData(1, {load}));

        return success.report(__func__);
      }

      /// Each terminal selects phases independently. Only the device map can repeat one.
      TestOutcome terminalMapping()
      {
        static_assert(!std::is_base_of_v<EMT::Component<double, size_t>,
                                         EMT::BusBase<double, size_t>>);
        TestStatus            success = true;
        auto                  data    = makeSystemData(3);
        TransferT::ModelDataT transfer_data;
        transfer_data.disambiguation_string = "T";
        transfer_data.buses                 = {{Terminals::sense, {1, {3, 1}}}, {Terminals::inject, {1, {1, 2}}}};
        data.device.push_back(EMT::deviceData(TransferT::MANIFEST, transfer_data));
        using FollowerT = Follower<double, size_t>;
        FollowerT::ModelDataT follower_data;
        follower_data.disambiguation_string = "F";
        data.device.push_back(EMT::deviceData(FollowerT::MANIFEST, follower_data));
        auto state = makeState({.omega = 4.0, .values = {{1, 2}, {3, 4}, {5, 6}}});

        SystemT system(data);
        system.applyState(state);
        success *= system.allocate() == 0;

        auto& bus      = *system.getBus(1);
        auto& transfer = static_cast<TransferT&>(*system.getComponent("Transconductance_T"));
        auto& follower = *system.getComponent("Follower_F");

        const auto& sense   = transfer.getBusPorts()[Terminals::sense];
        const auto& inject  = transfer.getBusPorts()[Terminals::inject];
        const auto  omega   = bus.initialVoltage().omega;
        success            *= sense.initialVoltage().matches({omega, {{5, 6}, {1, 2}}});
        const std::array<size_t, 3> phases{2, 1, 2};
        success *= inject.initialVoltage(phases).matches({omega, {{3, 4}, {1, 2}, {3, 4}}});
        success *= inject.size(std::array<size_t, 1>{3}) == 0;

        success          *= bus.initialize() == 0 && follower.initialize() == 0;
        success          *= isEqual(sense.voltage(0), 5.0);
        success          *= isEqual(sense.voltageDerivative(1), -2.0 * omega);
        success          *= transfer.size() == 0 && transfer.nnz() == 3;
        success          *= system.size() == 4 && system.nnz() == 3;
        success          *= system.evaluateResidual() == 0;
        success          *= matches("injections", bus.getResidual(), {1.0, 10.0, 0.0});
        success          *= matches("signal only", follower.getResidual(), {0.0});
        const auto input  = follower.openInput("u");
        success          *= input && input->size == 1 && input->offset == transfer.inputSize();

        const auto  jacobian  = evaluateJacobian(system);
        const auto* v         = bus.getVariableIndices().getData();
        success              *= isEqual(jacobian[v[0]], {{v[0], 1.0}});
        success              *= isEqual(jacobian[v[1]], {{v[2], 2.0}});

        // A purely algebraic voltage in another column does not constrain its slope.
        auto algebraic  = makeState({.omega = 4.0, .values = {{0, 0}, {0, 0}, {0, 1}}});
        success        *= initializes(data, algebraic);
        success        *= !initializes(data, state);

        // Same count, different column. Rebinding permits a new pattern.
        transfer.change_column  = true;
        success                *= system.evaluateJacobian() < 0;
        success                *= system.allocate() == 0;
        const auto rebound      = evaluateJacobian(system);

        success *= isEqual(rebound[bus.getVariableIndex(0)], {{bus.getVariableIndex(2), 1.0}});

        auto& selection  = data.device[0].buses.at("sense").phases;
        selection        = {1, 1};
        success         *= rejects(data);
        selection        = {1, 4};
        success         *= rejects(data);
        selection        = {1};
        success         *= rejects(data);

        selection                         = {0, 1};
        success                          *= rejects(data);
        data.device[0].buses.at("sense")  = {2, {1, 2}};
        success                          *= rejects(data);

        // The follower alone needs neither bus variables nor coupling rows.
        data.bus.clear();
        data.device.erase(data.device.begin());
        state.buses.clear();
        SystemT standalone(data);
        standalone.applyState(state);
        success *= standalone.allocate() == 0;
        success *= throws<std::logic_error>([&]
                                            { standalone.applyState(state); });
        success *= standalone.set("Follower_F", "u", {7.0});
        success *= standalone.initialize() == 0;
        success *= matches("follower", standalone.y(), {7.0});
        success *= standalone.set("Follower_F", "u", {3.0});
        success *= standalone.initialize() == 0;
        success *= matches("follower", standalone.y(), {3.0});

        return success.report(__func__);
      }

      /// A rejected replacement cannot leave a usable mixture of two states.
      TestOutcome stateReplacement()
      {
        TestStatus success = true;
        const auto data    = withCapacitors(makeSystemData(1), {makeCapacitorData("C1", 1)});
        SystemT    system(data);
        const auto first  = makeState(constant({1.0}), {{"C1", {{"x", constant({2.0})}}}});
        success          *= throws<std::invalid_argument>([&]
                                                 { system.applyState(makeState(constant({1.0, 2.0}), first.devices)); });
        system.applyState(first);
        success *= throws<std::invalid_argument>([&]
                                                 { system.applyState(makeState(constant({3.0}))); });
        success *= !system.verify().passed();
        success *= throws<std::runtime_error>([&]
                                              { system.allocate(); });
        system.applyState(first);
        success *= system.allocate() == 0;
        success *= system.initialize() == 0;
        success *= matches("voltage", system.getBus(1)->y(), {1.0});
        success *= matches("capacitance and filter", system.getComponent("VariableCapacitor_C1")->y(), {4.0, 2.0});
        return success.report(__func__);
      }

      /// A model can use the derivative of a bus voltage, and an input that no signal supplies.
      TestOutcome externalVariables()
      {
        TestStatus success = true;

        SystemT system(withCapacitors(makeSystemData(2), {makeCapacitorData("C1", 2)}));

        const DeviceStateT c1{{"x", constant({0.5, 1.5})}};
        system.applyState(makeState(constant({1.0, 2.0}), {{"C1", c1}}));
        success *= throws<std::logic_error>([&]
                                            { system.set("VariableCapacitor_C1", "u", {0.5, 1.5}); });
        success *= system.allocate() == 0;
        success *= system.initialize() == 0;

        auto&       bus   = *system.getBus(1);
        auto*       model = static_cast<CapacitorT*>(system.getComponent("VariableCapacitor_C1"));
        const auto* v     = bus.getVariableIndices().getData();
        const auto* y     = model->getVariableIndices().getData();

        // Until commanded, an open input is zero. A rejected change leaves every phase intact.
        success *= matches("unforced", model->yp(), {-0.5, -4.5, -0.5, -1.5});
        success *= system.set("VariableCapacitor_C1", "u", {0.5, 1.5});
        success *= !system.set("VariableCapacitor_C1", "u", {0.5, 1.5});
        success *= throws<std::invalid_argument>([&]
                                                 { system.set("VariableCapacitor_C1", "u", {0.0}); });
        success *= throws<std::invalid_argument>([&]
                                                 { system.set("VariableCapacitor_C1", "u", {4.0, std::numeric_limits<double>::infinity()}); });
        success *= system.initialize() == 0;
        success *= matches("at rest", model->yp(), {0.0, 0.0, 0.0, 0.0});

        success *= system.setAbsoluteTolerance(0.001) == 0;
        success *= matches("voltage tolerance", bus.absoluteTolerance(), {1.0, 1.0});

        success         *= system.tagDifferentiable() == 0;
        const auto& tag  = system.tag();
        success         *= tag[v[0]] && tag[v[1]];
        success         *= !tag[y[0]] && !tag[y[1]] && tag[y[2]] && tag[y[3]];

        assign(bus.yp(), {2.0, -4.0});
        assign(model->y(), {0.25, 0.5, 1.0, 2.0});
        assign(model->yp(), {0.0, 0.0, 0.25, 0.5});
        success *= system.evaluateResidual() == 0;
        success *= matches("balance", bus.getResidual(), {-0.5, 2.0});
        success *= matches("capacitor", model->getResidual(), {0.75, 3.5, -0.75, -1.0});

        // The open input has a writable block and no Jacobian column.
        const auto command  = model->openInput("u");
        success            *= command && command->size == 2 && command->offset == 2;
        success            *= !model->openInput("missing");
        auto jacobian       = evaluateJacobian(system);
        success            *= isEqual(jacobian[v[0]], {{v[0], -0.125}, {y[0], -2.0}});
        success            *= isEqual(jacobian[y[0]], {{y[0], -1.0}, {y[2], 2.0}});
        success            *= isEqual(jacobian[y[2]], {{y[2], -1.5}});

        const auto unweighted  = evaluateJacobian(system, 0.0);
        success               *= isEqual(unweighted[v[0]], {{v[0], 0.0}, {y[0], -2.0}});
        success               *= isEqual(unweighted[y[2]], {{y[2], -1.0}});

        // The derivatives of a nonlinear model depend on its variables.
        assign(model->y(), {0.25, 0.5, 3.0, 2.0});
        assign(bus.yp(), {5.0, -4.0});
        jacobian  = evaluateJacobian(system);
        success  *= isEqual(jacobian[v[0]], {{v[0], -0.125}, {y[0], -5.0}});
        success  *= isEqual(jacobian[y[0]], {{y[0], -1.0}, {y[2], 6.0}});

        model->coupling_status  = 2;
        success                *= system.evaluateResidual() == 2;
        success                *= system.evaluateJacobian() == 2;
        success                *= system.initialize() == 2;
        model->internal_status  = -1;
        success                *= system.evaluateResidual() == -1;
        success                *= system.evaluateJacobian() == -1;
        success                *= system.initialize() == -1;

        // An input and an output do not belong to the capacitor's state.
        const auto single = withCapacitors(makeSystemData(1), {makeCapacitorData("C1", 1)});
        for (const auto* port : {"u", "c"})
        {
          const DeviceStateT invalid{{"x", constant({0.5})}, {port, constant({1.0})}};
          success *= throws<std::invalid_argument>([&]
                                                   { SystemT(single).applyState(makeState(constant({1.0}), {{"C1", invalid}})); });
        }

        return success.report(__func__);
      }

      /// A signal connects an input to the variables of its source, whatever the order of the devices.
      TestOutcome signals()
      {
        TestStatus success = true;

        auto reader                             = makeCapacitorData("C1", 2);
        auto source                             = makeCapacitorData("C2", 2);
        source.signal_outputs[SignalOutputs::c] = 7;
        reader.signal_inputs[SignalInputs::u]   = 7;

        const auto data = makeSystemData(2);
        SystemT    system(withCapacitors(data, {reader, source}));
        success *= system.allocate() == 0;
        success *= system.size() == 10;

        auto*       capacitor  = static_cast<CapacitorT*>(system.getComponent("VariableCapacitor_C1"));
        const auto& input      = capacitor->getPorts().in[SignalInputs::u];
        success               *= throws<std::invalid_argument>([&]
                                                 { input.signalVariableIndices(1); });

        auto& source_model  = *system.getComponent("VariableCapacitor_C2");
        success            *= !capacitor->openInput("u");
        assign(capacitor->y(), {0.25, 0.5, 1.5, 2.0});
        assign(source_model.y(), {0.5, 4.0, 1.0, 2.0});
        success *= system.evaluateResidual() == 0;
        success *= matches("C1", capacitor->getResidual(), {2.0, 3.5, -1.0, 2.0});
        success *= matches("C2", source_model.getResidual(), {0.5, 0.0, -1.0, -2.0});

        const auto jacobian  = evaluateJacobian(system);
        const auto c1        = capacitor->getVariableIndex(2);
        success             *= isEqual(jacobian[c1], {{c1, -1.5}, {source_model.getVariableIndex(0), 1.0}});

        // A signal has one source, with an entry for each phase of its readers.
        const auto disconnected = [&data](const std::vector<CapacitorDataT>& capacitors)
        {
          return throws<std::invalid_argument>([&]
                                               { SystemT(withCapacitors(data, capacitors)).allocate(); });
        };
        auto second                   = source;
        second.disambiguation_string  = "C3";
        auto single                   = makeCapacitorData("C1", 1);
        single.signal_inputs          = reader.signal_inputs;
        single.buses.begin()->second  = {1, {1}};
        success                      *= disconnected({reader});
        success                      *= disconnected({reader, source, second});
        success                      *= disconnected({single, source});

        // Use the same physical state with an open input, a connection, and feedback.
        const auto state = makeState(constant({0.0, 0.0}),
                                     {{"C1", {{"x", constant({0.5, 3.0})}}},
                                      {"C2", {{"x", constant({1.0, 2.0})}}}});
        auto       open  = reader;
        open.signal_inputs.clear();
        SystemT commanded(withCapacitors(makeSystemData(2), {open, source}));
        commanded.applyState(state);
        success *= commanded.allocate() == 0;
        success *= commanded.set("VariableCapacitor_C1", "u", {1.0, 4.0});
        success *= commanded.set("VariableCapacitor_C2", "u", {1.0, 2.0});
        success *= commanded.initialize() == 0;
        success *= matches("commanded", commanded.getComponent("VariableCapacitor_C1")->yp(), {0.5, 6.0, 0.5, 1.0});

        for (const auto& order : {std::vector{reader, source}, std::vector{source, reader}})
        {
          SystemT connected(withCapacitors(makeSystemData(2), order));
          connected.applyState(state);
          success     *= connected.allocate() == 0;
          success     *= throws<std::invalid_argument>([&]
                                                   { connected.set("VariableCapacitor_C1", "u", {0.0, 0.0}); });
          success     *= connected.set("VariableCapacitor_C2", "u", {1.0, 2.0});
          success     *= connected.initialize() == 0;
          auto* model  = connected.getComponent("VariableCapacitor_C1");
          success     *= matches("c and x", model->y(), {0.25, 9.0, 0.5, 3.0});
          success     *= matches("dc and dx", model->yp(), {0.5, 6.0, 0.5, 1.0});
          success     *= matches("connected", model->getResidual(), {0.0, 0.0, 0.0, 0.0});
        }

        reader.signal_outputs[SignalOutputs::c] = 9;
        source.signal_inputs[SignalInputs::u]   = 9;
        SystemT feedback(withCapacitors(makeSystemData(2), {reader, source}));
        feedback.applyState(state);
        success *= feedback.allocate() == 0;
        success *= feedback.initialize() == 0;
        success *= matches("feedback", feedback.getComponent("VariableCapacitor_C2")->yp(), {-1.5, 28.0, -0.75, 7.0});

        return success.report(__func__);
      }

      /// The load exposes the injection variables directly to a vector input.
      TestOutcome currentSignal()
      {
        TestStatus    success = true;
        VectorFitData resistance;
        resistance.D                                    = {{2.0, 0.0}, {0.0, 2.0}};
        auto load                                       = makeLoadData("LD1", resistance, 2);
        load.signal_outputs[EMT::LoadZSignalOutputs::i] = 8;
        auto reader                                     = makeCapacitorData("C1", 2);
        reader.signal_inputs[SignalInputs::u]           = 8;
        SystemT system(withCapacitors(makeSystemData(2, {load}), {reader}));
        success        *= system.allocate() == 0;
        auto& producer  = *system.getComponent("LoadZ_LD1");
        auto& consumer  = *system.getComponent("VariableCapacitor_C1");
        assign(producer.y(), {3.0, 4.0});
        assign(consumer.y(), {0.5, 4.0, 1.0, 2.0});
        success             *= system.evaluateResidual() == 0;
        success             *= matches("C1", consumer.getResidual(), {0.5, 0.0, 2.0, 2.0});
        const auto jacobian  = evaluateJacobian(system);
        const auto row       = consumer.getResidualIndices().getData()[3];
        success             *= isEqual(jacobian[row], {{producer.getVariableIndex(1), 1.0}, {consumer.getVariableIndex(3), -1.5}});
        return success.report(__func__);
      }

      /// An event sets the entries of an input that no signal drives.
      TestOutcome events()
      {
        TestStatus success = true;

        auto load   = makeLoadData("LD1", makeImpedance(2.0), constant({0.0}));
        auto reader = makeCapacitorData("C2", constant({0.0}), constant({0.0}));

        load.signal_outputs[EMT::LoadZSignalOutputs::i] = 8;
        reader.signal_inputs[SignalInputs::u]           = 8;

        SystemT system(withCapacitors(makeSystemData(constant({0.0}), {load}), {makeCapacitorData("C1", constant({0.5}), constant({0.25})), reader}));
        success *= system.allocate() == 0;
        success *= system.initialize() == 0;

        const std::vector<SystemT::InputChange> invalid{
            {"VariableCapacitor_C1", "u", {2.0}},
            {"VariableCapacitor_C2", "u", {1.0}}};
        success *= throws<std::invalid_argument>([&]
                                                 { system.set(invalid); });

        // A change is a discontinuity. The filter follows the new command.
        success *= !system.set("VariableCapacitor_C1", "u", {0.5});
        success *= system.set("VariableCapacitor_C1", "u", {2.0});
        success *= system.sizeRoots() == 0;
        success *= system.evaluateResidual() == 0;
        success *= matches("C1", system.getComponent("VariableCapacitor_C1")->getResidual(), {0.0, 1.5});

        const auto refuses = [&system](const char* label, const char* input, const std::vector<double>& values)
        {
          return throws<std::invalid_argument>([&]
                                               { system.set(label, input, values); });
        };
        success *= refuses("VariableCapacitor_C3", "u", {2.0});
        success *= refuses("VariableCapacitor_C1", "c", {2.0});
        success *= refuses("VariableCapacitor_C1", "u", {2.0, 2.0});
        success *= refuses("VariableCapacitor_C2", "u", {2.0});

        return success.report(__func__);
      }

      /// A monitor reports each phase of an internal variable, or a value computed from the external ones.
      TestOutcome monitors()
      {
        TestStatus success = true;

        auto load      = makeLoadData("LD1", makeImpedance(2.0));
        auto capacitor = makeCapacitorData("C1", 1);

        load.buses[EMT::LoadZBuses::bus].phases                  = {2};
        capacitor.buses[EMT::VariableCapacitorBuses::bus].phases = {2};

        const auto data = withCapacitors(makeSystemData(2, {load}), {capacitor});

        Model::MonitorSpec all;
        all.monitors = json::parse(R"({
          "Bus": {"*": ["v"]},
          "LoadZ": {"*": ["i"]},
          "VariableCapacitor": {"C1": ["i"]}
        })")
                           .get<Model::MonitorSelection>();

        // An empty list for a device replaces the default of its class.
        auto subset                     = all;
        subset.monitors["LoadZ"]["LD1"] = {};

        std::ostringstream all_output;
        std::ostringstream subset_output;
        std::ostringstream empty_output;
        SystemT            system(data);
        success *= system.addMonitorSink(all, all_output) == 0;
        success *= system.addMonitorSink(subset, subset_output) == 0;
        success *= system.addMonitorSink({}, empty_output) == 0;
        success *= system.allocate() == 0;
        success *= system.monitoring();
        // Rebinding must preserve each selected column exactly once.
        success *= system.allocate() == 0;
        success *= system.addMonitorSink(all, all_output) != 0;

        assign(system.getBus(1)->y(), {1.0, 2.0});
        assign(system.getBus(1)->yp(), {4.0, -2.0});
        assign(system.getComponent("LoadZ_LD1")->y(), {3.0});
        assign(system.getComponent("VariableCapacitor_C1")->y(), {0.25, 0.5});
        system.updateTime(0.5, 0.0);
        system.printMonitoredVariables();
        system.stopMonitor();

        const auto writes = [](const std::ostringstream&  output,
                               const std::string&         names,
                               const std::vector<double>& values)
        {
          std::istringstream lines(output.str());
          std::string        header;
          std::string        row;
          std::getline(lines, header);
          std::getline(lines, row);
          return header == names && Tokenizer<double>(row, ',')() == values
                 && !std::getline(lines, row);
        };
        success *= writes(all_output,
                          "t,Bus_1_v[1],Bus_1_v[2],LoadZ_LD1_i,VariableCapacitor_C1_i",
                          {0.5, 1.0, 2.0, 3.0, 0.5});
        success *= writes(subset_output,
                          "t,Bus_1_v[1],Bus_1_v[2],VariableCapacitor_C1_i",
                          {0.5, 1.0, 2.0, 0.5});
        success *= empty_output.str().empty();

        // A system monitors nothing by default.
        SystemT unmonitored(data);
        success *= unmonitored.allocate() == 0;
        success *= !unmonitored.monitoring();

        auto unknown                     = all;
        unknown.monitors["LoadZ"]["LD1"] = {"v"};
        SystemT invalid(data);
        success *= invalid.addMonitorSink(unknown, empty_output) == 0;
        success *= throws<std::invalid_argument>([&invalid]
                                                 { invalid.allocate(); });
        success *= empty_output.str().empty();

        return success.report(__func__);
      }

      /// The same registry parses, initializes and builds a user model before its source.
      TestOutcome registry()
      {
        TestStatus success   = true;
        auto       model     = json::parse(CASE);
        const auto capacitor = json::parse(R"({
          "class":"VariableCapacitor", "id":"C1",
          "ports":{"bus":[1, 2], "u":8}, "params":{"num_phases":1}
        })");
        auto&      devices   = model["devices"];
        devices.insert(devices.begin(), capacitor);
        model["signals"] = json::parse(R"([{"name":"current","signal_id":8}])");
        std::istringstream input(model.dump());
        auto               data   = EMT::parseSystemModelData(input);
        auto               state  = json::parse(R"({
          "buses":{"1":{"v":[2.0,0.0]}},
          "devices":{"C1":{"x":[0.5]},"LD1":{"i":[0.0]}}
        })");
        success                  *= initializes(data, state.get<StateDataT>());

        // Required fields belong to the device even if its input is connected.
        state["devices"]["C1"]  = json::object();
        success                *= throws<std::invalid_argument>([&]
                                                 { SystemT(data).applyState(state.get<StateDataT>()); });

        // IDs are shared across classes in state and event files.
        devices[0]["id"] = "LD1";
        std::istringstream duplicate(model.dump());
        success                              *= throws<std::invalid_argument>([&]
                                                 { EMT::parseSystemModelData(duplicate); });
        data.device[0].disambiguation_string  = "LD1";
        success                              *= rejects(data);
        return success.report(__func__);
      }

      /// A case file gives the data of each bus and device, and malformed entries are rejected.
      TestOutcome caseFile()
      {
        TestStatus success = true;

        auto model = json::parse(CASE);
        model["devices"].push_back(json::parse(R"({
          "class": "VoltageSource", "id": "VS1", "ports": {"bus": 1},
          "params": {"num_phases": 2, "E": [1, 1.5], "phi": [0, 2], "omega": 4.0,
                     "Y": {"D": [[1.0, 0.0], [0.0, 1.0]]}}
        })"));
        std::istringstream input(model.dump());
        const auto         data   = EMT::parseSystemModelData(input);
        const auto&        bus    = data.bus.at(0);
        const auto         load   = EMT::componentData<LoadZDataT>(data.device.at(0));
        const auto         source = EMT::componentData<EMT::VoltageSourceData<double, size_t>>(data.device.at(1));

        success              *= isEqual(data.freq_base, 60.0) && isEqual(data.va_base, 1.0e6);
        success              *= bus.bus_id == 1;
        success              *= load.label() == "LoadZ_LD1";
        const auto& terminal  = load.buses.at(EMT::LoadZBuses::bus);
        success              *= terminal.number == 1 && terminal.phases == std::vector<size_t>{2};
        success              *= load.signal_outputs.at(EMT::LoadZSignalOutputs::i) == 8;
        success              *= std::get<VectorFitData>(load.parameters.at(EMT::LoadZParameters::Z)).E == EMT::Matrix<double>{{0.25}};

        const auto& e    = source.parameters.at(EMT::VoltageSourceParameters::E);
        const auto& phi  = source.parameters.at(EMT::VoltageSourceParameters::phi);
        success         *= std::get<std::vector<double>>(e) == std::vector<double>{1.0, 1.5};
        success         *= std::get<std::vector<size_t>>(phi) == std::vector<size_t>{0, 2};
        success         *= !rejects(data);

        const std::vector<std::pair<const char*, json>> invalid_entries{
            {"/buses/0/number", 1.5},
            {"/buses/0/class", "LoadZ"},
            {"/buses/0/params/R", 1.0},
            {"/buses/0/ports", {{"v", 8}}},
            {"/devices/0/class", "Bus"},
            {"/devices/0/params/R", 1.0},
            {"/devices/0/params/Z/F", 1.0},
            {"/devices/1/params/E", {1, true}},
            {"/devices/0/ports/bus2", 1},
            {"/devices/0/ports/bus", "1"},
            {"/devices/0/ports/bus", {1}},
            {"/devices/0/ports/bus", {1, 0.5}},
            {"/devices/0/ports/i", {8, 1}},
            {"/devices/0/id", ""},
            {"/devices/0/id", "LD:1"},
        };
        for (const auto& [entry, value] : invalid_entries)
        {
          auto invalid                       = model;
          invalid[json::json_pointer(entry)] = value;
          std::istringstream malformed(invalid.dump());
          success *= throws<std::invalid_argument>([&]
                                                   { EMT::parseSystemModelData(malformed); });
        }

        return success.report(__func__);
      }

      /// Two parallel conductors link different phases of two buses.
      TestOutcome sourceAndLine()
      {
        TestStatus success = true;

        // The source injects 3 A. The 2 V drop drives 1 A and 2 A to the load.
        std::istringstream input(R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [{"number": 1, "class": "Bus",
                     "params": {"num_phases": 2, "base_voltage_kv": 1.0}},
                    {"number": 2, "class": "Bus",
                     "params": {"num_phases": 2, "base_voltage_kv": 1.0}}],
          "devices": [
            {"class": "VoltageSource", "id": "VS", "ports": {"bus": [1, 2], "i": 7},
             "params": {"num_phases": 1, "E": [6], "phi": [0.7853981633974483],
                        "Y": {"D": [[1.5]]}}},
            {"class": "LineLumped", "id": "L", "ports": {"bus1": [1, 2], "bus2": [2, 1], "i12": 8},
             "params": {"num_phases": 1, "num_conductors": 2,
                        "conductors": [1, 1], "dx": 2,
                        "Zp": {"D": [[1, 0], [0, 0.5]]}}},
            {"class": "LoadZ", "id": "LD", "ports": {"bus": [2, 1]},
             "params": {"num_phases": 1, "Z": {"D": [[0.6666666666666666]]}}}
          ]
        })");
        std::istringstream state(R"({
          "buses": {"1": {"v": [0, 4]}, "2": {"v": [2, 0]}},
          "devices": {"VS": {"i": [3]}, "L": {"i12": [1, 2]}, "LD": {"i": [-3]}}
        })");
        const auto         data = EMT::parseSystemModelData(input);
        auto               op   = EMT::parseState(state);

        // Read phase currents at the source and conductor currents on the line.
        auto source_reader                                           = makeCapacitorData("C1", 1);
        auto line_reader                                             = makeCapacitorData("C2", 2);
        source_reader.buses[EMT::VariableCapacitorBuses::bus].phases = {2};
        source_reader.signal_inputs[SignalInputs::u]                 = 7;
        line_reader.signal_inputs[SignalInputs::u]                   = 8;
        op.devices["C1"]["x"]                                        = constant({3.0});
        op.devices["C2"]["x"]                                        = constant({1.0, 2.0});

        SystemT system(withCapacitors(data, {source_reader, line_reader}));
        system.applyState(op);
        Model::MonitorSpec selection;
        selection.monitors = {{"VoltageSource", {{"VS", {"u", "i"}}}},
                              {"LineLumped", {{"L", {"i12"}}}}};
        std::ostringstream output;
        success *= system.addMonitorSink(selection, output) == 0;
        success *= system.allocate() == 0;
        success *= system.initialize() == 0;
        success *= matches("source reader", system.getComponent("VariableCapacitor_C1")->yp(), {0.0, 0.0});
        success *= matches("line reader", system.getComponent("VariableCapacitor_C2")->yp(), {0.0, 0.0, 0.0, 0.0});
        assign(system.getComponent("VoltageSource_VS")->y(), {2.5, -3.25});
        assign(system.getComponent("LineLumped_L")->y(), {-1.5, 2.25});
        system.printMonitoredVariables();
        system.stopMonitor();
        std::istringstream lines(output.str());
        std::string        header;
        std::string        values;
        std::getline(lines, header);
        std::getline(lines, values);
        success *= header == "t,VoltageSource_VS_u,VoltageSource_VS_i,LineLumped_L_i12[1],LineLumped_L_i12[2]";
        success *= Tokenizer<double>(values, ',')() == std::vector<double>{0.0, 2.5, -3.25, -1.5, 2.25};
        success *= jacobianMatchesResidual(system);

        return success.report(__func__);
      }

      /// A state file gives the values of each bus and device, or is rejected.
      TestOutcome stateFile()
      {
        TestStatus success = true;

        constexpr const char* STATE = R"({
          "frequency": 0.5,
          "buses": {"1": {"v": [1.0, 2.0]}},
          "devices": {"LD1": {"i": [[3.0, 4.0]]}}
        })";

        std::istringstream case_input(CASE);
        std::istringstream state_input(STATE);
        const auto         data  = EMT::parseSystemModelData(case_input);
        const auto         state = EMT::parseState(state_input);

        success *= state.buses.at(1).v.matches(constant({1.0, 2.0}));
        success *= state.devices.at("LD1").at("i").matches(
            {.omega = std::numbers::pi, .values = {{3.0, 4.0}}});

        const std::vector<std::pair<const char*, json>> invalid_entries{
            {"/frequency", 0.0},
            {"/buses/1", json::object()},
            {"/buses/2", {{"v", {5.0}}}},
            {"/devices", {{"LD2", {{"i", {5.0}}}}}},
            {"/devices/extra", json::object()},
            {"/devices/LD1", json::object()},
            {"/devices/LD1/z", {5.0}},
            {"/devices/LD1/i", 5.0},
            {"/devices/LD1/i", {false}},
            {"/devices/LD1/i", {{5.0, 6.0, 7.0}}},
        };
        for (const auto& [entry, value] : invalid_entries)
        {
          auto invalid                        = json::parse(STATE);
          invalid[json::json_pointer(entry)]  = value;
          success                            *= throws([&]
                            { SystemT(data).applyState(invalid.get<StateDataT>()); });
        }
        auto no_frequency = json::parse(STATE);
        no_frequency.erase("frequency");
        success *= throws([&]
                          { no_frequency.get<StateDataT>(); });

        // One phase, but a current for two
        auto misshaped                       = state;
        misshaped.devices.at("LD1").at("i")  = constant({1.0, 2.0});
        success                             *= !initializes(data, misshaped);

        return success.report(__func__);
      }

    private:
      static constexpr const char* CASE = R"({
        "params": {"freq_base": 60.0, "va_base": 1.0e6},
        "buses": [{"number": 1, "class": "Bus",
                   "params": {"num_phases": 2, "base_voltage_kv": 1.0}}],
        "devices": [{"class": "LoadZ", "id": "LD1", "ports": {"bus": [1, 2], "i": 8},
                     "params": {"num_phases": 1,
                                "Z": {"D": [[2.0]], "E": [[0.25]],
                                      "poles": [[-4.0, 0.0]],
                                      "residues": [[[[8.0, 0.0]]]]}}}]
      })";

      static SystemDataT withCapacitors(SystemDataT                        data,
                                        const std::vector<CapacitorDataT>& capacitors)
      {
        for (const auto& capacitor : capacitors)
        {
          data.device.push_back(EMT::deviceData(CapacitorT::MANIFEST, capacitor));
        }
        return data;
      }

      /// Variable capacitor at bus 1
      static CapacitorDataT makeCapacitorData(const char* id, size_t num_phases)
      {
        CapacitorDataT data;
        data.device_class          = "VariableCapacitor";
        data.disambiguation_string = id;
        data.buses                 = {{EMT::VariableCapacitorBuses::bus, {1, {}}}};

        data.parameters[EMT::VariableCapacitorParameters::num_phases] = num_phases;
        return data;
      }
    };
  } // namespace Testing
} // namespace GridKit
