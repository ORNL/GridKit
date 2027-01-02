/**
 * @file SystemTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Tests of the EMT system, its buses and signals.
 */

#pragma once

#include <array>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include <GridKit/Model/EMT/ComponentRegistry.hpp>
#include <GridKit/Model/EMT/SystemModel.hpp>

#include "PortModels.hpp"
#include "TestHelpers.hpp"
#include "VariableCapacitor.hpp"

namespace GridKit
{
  namespace Testing
  {
    class SystemTests
    {
      using TransferT      = Transconductance<double, size_t>;
      using CapacitorT     = EMT::VariableCapacitor<double, size_t>;
      using CapacitorDataT = CapacitorT::ModelDataT;
      using SignalInputs   = EMT::VariableCapacitorSignalInputs;
      using SignalOutputs  = EMT::VariableCapacitorSignalOutputs;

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

    private:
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
