/**
 * @file SystemTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Tests of the EMT system, its buses, signals, monitors and input files.
 */

#pragma once
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <numbers>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <variant>
#include <vector>

#include <nlohmann/json.hpp>

#include <GridKit/Model/EMT/CaseReader.hpp>
#include <GridKit/Model/EMT/Component/Source/VoltageSource/VoltageSourceData.hpp>
#include <GridKit/Model/EMT/SystemModel.hpp>
#include <GridKit/Model/EMT/SystemModelDataJSONParser.hpp>
#include <GridKit/Model/SparseAssembly.hpp>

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

        const auto load = makeLoadData("LD1", makeImpedance(2.0), constant({0.0}));
        const auto data = makeSystemData(constant({0.0}), {load});

        success *= !rejects(data);

        auto invalid       = data;
        invalid.freq_base  = 0.0;
        success           *= rejects(invalid);

        invalid          = data;
        invalid.va_base  = 0.0;
        success         *= rejects(invalid);

        invalid = data;
        invalid.bus[0].parameters.erase(EMT::BusParameters::base_voltage_kv);
        success *= rejects(invalid);

        success *= rejects(makeSystemData(constant({})));

        invalid = data;
        invalid.bus.push_back(invalid.bus[0]);
        success *= rejects(invalid);

        invalid = data;
        invalid.device.push_back(invalid.device[0]);
        success *= rejects(invalid);

        return success.report(__func__);
      }

      /// An inductance of 0.25 H and a capacitance of 0.25 F, which resonate at 4 rad/s, start in steady state.
      TestOutcome operatingPoint()
      {
        TestStatus success = true;

        auto       inductance  = makeLoadData("L1", makeImpedance(0.0, 0.25), {.omega = 4.0, .values = {{1.0, 1.0}}});
        const auto capacitance = makeLoadData("C1", makePoleImpedance(4.0, 0.0), {.omega = 4.0, .values = {{-1.0, -1.0}}});

        InitialValue v{.omega = 4.0, .values = {{1.0, -1.0}}};
        TimedSystem  system(makeSystemData(v, {inductance, capacitance}));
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
        success *= initializes(makeSystemData(v, {inductance, capacitance}));

        // The inductive current has the same value but not the same frequency.
        inductance.initial_values[EMT::LoadZInitialValues::i].omega  = 2.0;
        success                                                     *= !initializes(makeSystemData(v, {inductance, capacitance}));

        auto missing = makeSystemData(v);
        missing.bus[0].initial_values.clear();
        success *= !initializes(missing);

        return success.report(__func__);
      }

      /// The currents into each phase sum to zero, and so do their derivatives if every current is differential.
      TestOutcome currentBalance()
      {
        TestStatus success = true;

        const auto INDUCTANCE = makeImpedance(0.0, 0.5);

        const auto one  = makeLoadData("LD1", INDUCTANCE, constant({1.0}));
        success        *= initializes(makeSystemData(constant({0.0}), {one, makeLoadData("LD2", INDUCTANCE, constant({-1.0}))}));
        success        *= !initializes(makeSystemData(constant({0.0}), {one}));

        // Both inductive currents are zero at t = 0 and fall at 2 A/s.
        const InitialValue v{.omega = 4.0, .values = {{1.0, 0.0}}};
        const auto         falling  = makeLoadData("LD1", INDUCTANCE, {.omega = 4.0, .values = {{0.0, 0.5}}});
        success                    *= !initializes(makeSystemData(v, {falling, makeLoadData("LD2", INDUCTANCE, {.omega = 4.0, .values = {{0.0, 0.5}}})}));

        // A resistance can balance the inductive current at t = 0 with a different slope.
        const InitialValue voltage{.omega = 4.0, .values = {{1.0, -2.0}}};
        const auto         inductor  = makeLoadData("LD1", INDUCTANCE, {.omega = 4.0, .values = {{1.0, 0.5}}});
        const auto         resistor  = makeLoadData("LD2", makeImpedance(1.0), {.omega = 4.0, .values = {{-1.0, 2.0}}});
        success                     *= initializes(makeSystemData(voltage, {inductor, resistor}));

        // The same network, assembled a device at a time with no retained bus.
        auto group   = makeSystemData(voltage, {inductor, resistor});
        auto devices = std::move(group.device);
        group.device.clear();
        SystemDataT header;
        header.freq_base = group.freq_base;
        header.va_base   = group.va_base;
        SystemT compact(header, SystemT::Network::compact);
        compact.append(group);
        group.bus.clear();
        for (auto& device : devices)
        {
          group.device.clear();
          group.device.push_back(std::move(device));
          compact.append(group);
        }
        compact.releaseBuses();
        success *= compact.allocate() == 0 && compact.initialize() == 0;
        success *= jacobianMatchesResidual(compact);

        success *= !initializes(makeSystemData(constant({1.0}), {inductor, resistor}));

        SystemT charging(withCapacitors(makeSystemData(v, {falling}), {makeCapacitorData("C1", constant({1.0}), constant({1.0}))}));
        success *= charging.allocate() == 0;
        success *= charging.initialize() == 0;

        // Roundoff counts relative to the terms of an equation, here 1e-7 of 1e9.
        const auto LAG  = makePoleImpedance(7.0, -7.0);
        success        *= initializes(makeSystemData(constant({-1.0e9}), {makeLoadData("LD1", LAG, constant({1.0e9})), makeLoadData("LD2", makeImpedance(-1.0), constant({-1.0e9}))}));

        return success.report(__func__);
      }

      /// A device connects to a bus, or to one phase of it.
      /// Duplicate entries keep their order, even across empty rows.
      TestOutcome assembly()
      {
        TestStatus                success = true;
        const std::vector<size_t> rows{2, 0, 2, 2, 0};
        const std::vector<size_t> cols{3, 2, 1, 3, 2};
        auto                      matrix  = Model::assembleSparse<double>(size_t{3}, size_t{4}, [&](const auto& add)
                                                    {
          for (size_t i=0;i<rows.size();++i)
          {
            add(rows[i],cols[i]);
          } });
        success                          *= matrix->getNnz() == 3 && matrix->getRowData()[1] == 1 && matrix->getRowData()[2] == 1;
        Model::ContributionMap<size_t> sources;
        sources.build(matrix->getNnz(), [&](const auto& add)
                      {
          for (size_t i=0;i<rows.size();++i)
          {
            add(Model::findEntry(*matrix,rows[i],cols[i]),i);
          } });
        success *= std::ranges::equal(sources[0], std::vector<size_t>{1, 4});
        success *= std::ranges::equal(sources[1], std::vector<size_t>{2});
        success *= std::ranges::equal(sources[2], std::vector<size_t>{0, 3});
        return success.report(__func__);
      }

      TestOutcome busPhases()
      {
        TestStatus success = true;

        auto load = makeLoadData("LD1", makeImpedance(2.0), constant({-2.0}));

        load.buses[EMT::LoadZBuses::bus].phases = {3};

        SystemT system(makeSystemData(constant({1.0, 2.0, 4.0}), {load}));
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

          success *= rejects(makeSystemData(constant({1.0, 2.0, 4.0}), {load}));
        }
        load.buses[EMT::LoadZBuses::bus]  = {2, {}};
        success                          *= rejects(makeSystemData(constant({1.0}), {load}));

        return success.report(__func__);
      }

      /// Each terminal selects phases independently. Only the device map can repeat one.
      TestOutcome terminalMapping()
      {
        static_assert(!std::is_base_of_v<EMT::Component<double, size_t>,
                                         EMT::BusBase<double, size_t>>);
        TestStatus success = true;
        auto       data    = json::parse(R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [{"number": 1, "class": "Bus",
                     "params": {"num_phases": 3, "base_voltage_kv": 1.0}}],
          "devices": [{"class": "Transconductance", "id": "T",
                       "ports": {"sense": [1, 3, 1], "inject": [1, 1, 2]}},
                      {"class": "Follower", "id": "F"}]
        })")
                        .get<SystemDataT>();
        EMT::applyState(json::parse(R"({
          "frequency": 60,
          "buses": {"1": {"v": [[1, 2], [3, 4], [5, 6]]}},
          "devices": {"T": {}, "F": {"u": [7]}}
        })"),
                        data);

        SystemT system(data);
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

        // The follower alone needs neither bus variables nor coupling rows.
        data.bus.clear();
        data.device.erase(data.device.begin());
        success *= initializes(data);

        return success.report(__func__);
      }

      /// A model can use the derivative of a bus voltage, and an input that no signal supplies.
      TestOutcome externalVariables()
      {
        TestStatus success = true;

        const auto capacitor = makeCapacitorData("C1", constant({0.5, 1.5}), constant({0.25, 2.25}));
        SystemT    system(withCapacitors(makeSystemData(constant({1.0, 2.0})), {capacitor}));
        success *= system.allocate() == 0;
        success *= system.initialize() == 0;

        auto&       bus   = *system.getBus(1);
        auto*       model = static_cast<CapacitorT*>(system.getComponent("VariableCapacitor_C1"));
        const auto* v     = bus.getVariableIndices().getData();
        const auto* y     = model->getVariableIndices().getData();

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

        // The capacitance must be the square of its command.
        const auto invalid = makeCapacitorData("C1", constant({0.5}), constant({0.5}));
        SystemT    inconsistent(withCapacitors(makeSystemData(constant({1.0})), {invalid}));
        success *= inconsistent.allocate() == 0;
        success *= inconsistent.initialize() != 0;

        return success.report(__func__);
      }

      /// A signal connects an input to the variables of its source, whatever the order of the devices.
      TestOutcome signals()
      {
        TestStatus success = true;

        VectorFitData resistance;
        resistance.D = {{2.0, 0.0}, {0.0, 2.0}};

        // The load current commands C2, whose capacitance commands C1.
        auto load   = makeLoadData("LD1", resistance, constant({0.5, 1.0}));
        auto reader = makeCapacitorData("C1", constant({0.25, 1.0}), constant({0.0625, 1.0}));
        auto source = makeCapacitorData("C2", constant({0.5, 1.0}), constant({0.25, 1.0}));

        load.signal_outputs[EMT::LoadZSignalOutputs::i] = 8;
        source.signal_inputs[SignalInputs::u]           = 8;
        source.signal_outputs[SignalOutputs::c]         = 7;
        reader.signal_inputs[SignalInputs::u]           = 7;

        const auto data = makeSystemData(constant({0.0, 0.0}), {load});
        SystemT    system(withCapacitors(data, {reader, source}));
        success *= system.allocate() == 0;

        // A signal adds no variable to those of the bus, the load, C1 and C2.
        success *= system.size() == 12;

        auto*       capacitor  = static_cast<CapacitorT*>(system.getComponent("VariableCapacitor_C1"));
        const auto& input      = capacitor->getPorts().in[SignalInputs::u];
        success               *= throws<std::invalid_argument>([&]
                                                 { input.signalVariableIndices(1); });

        auto& load_model    = *system.getComponent("LoadZ_LD1");
        auto& source_model  = *system.getComponent("VariableCapacitor_C2");
        success            *= !capacitor->openInput("u");
        assign(system.getBus(1)->y(), {1.0, 2.0});
        assign(load_model.y(), {3.0, 4.0});
        assign(capacitor->y(), {0.25, 0.5, 1.5, 2.0});
        assign(source_model.y(), {0.5, 4.0, 1.0, 2.0});
        success *= system.evaluateResidual() == 0;
        success *= matches("C1", capacitor->getResidual(), {2.0, 3.5, -1.0, 2.0});
        success *= matches("C2", source_model.getResidual(), {0.5, 0.0, 2.0, 2.0});

        const auto jacobian = evaluateJacobian(system);
        const auto c1       = capacitor->getVariableIndex(2);
        const auto c2       = source_model.getVariableIndex(3);

        success *= isEqual(jacobian[c1], {{c1, -1.5}, {source_model.getVariableIndex(0), 1.0}});
        success *= isEqual(jacobian[c2], {{load_model.getVariableIndex(1), 1.0}, {c2, -1.5}});

        // A signal has one source, with an entry for each phase of its readers.
        const auto disconnected = [&data](const std::vector<CapacitorDataT>& capacitors)
        {
          return throws<std::invalid_argument>([&]
                                               { SystemT(withCapacitors(data, capacitors)).allocate(); });
        };
        auto second                   = source;
        second.disambiguation_string  = "C3";
        auto single                   = makeCapacitorData("C1", constant({0.25}), constant({0.0625}));
        single.signal_inputs          = reader.signal_inputs;
        single.buses.begin()->second  = {1, {1}};
        success                      *= disconnected({reader});
        success                      *= disconnected({reader, source, second});
        success                      *= disconnected({single, source});

        // The state gives both ends of a signal the same waveform.
        reader.initial_values[EMT::VariableCapacitorInitialValues::u]  = constant({0.25, 0.5});
        success                                                       *= disconnected({reader, source});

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

        auto load      = makeLoadData("LD1", makeImpedance(2.0), constant({0.0}));
        auto capacitor = makeCapacitorData("C1", constant({0.5}), constant({0.25}));

        load.buses[EMT::LoadZBuses::bus].phases                  = {2};
        capacitor.buses[EMT::VariableCapacitorBuses::bus].phases = {2};

        auto data             = withCapacitors(makeSystemData(constant({0.0, 0.0}), {load}), {capacitor});
        success              *= !SystemT(data).monitoring();
        const auto selection  = json::parse(R"({
          "Bus": {"*": ["v"]},
          "LoadZ": {"*": ["i"], "LD1": []},
          "VariableCapacitor": {"C1": ["i"]}
        })");
        success              *= EMT::applyMonitors(selection, data);
        success              *= data.device[0].monitored_variables.empty();
        success              *= data.device[1].monitored_variables.contains("i");
        success              *= !EMT::applyMonitors(json::object(), data);
        success              *= throws<std::invalid_argument>([&]
                                                 { EMT::applyMonitors(json::parse(R"({"LoadZ":{"*":["v"]}})"), data); });

        auto all = selection;
        all["LoadZ"].erase("LD1");
        success *= EMT::applyMonitors(all, data);
        SystemT system(data);
        success *= system.allocate() == 0;
        success *= system.monitoring();
        // Rebinding must preserve each selected column exactly once.
        success *= system.allocate() == 0;
        success *= system.addMonitorSink({Model::VariableMonitorFormat::CSV}) != 0;

        assign(system.getBus(1)->y(), {1.0, 2.0});
        assign(system.getBus(1)->yp(), {4.0, -2.0});
        assign(system.getComponent("LoadZ_LD1")->y(), {3.0});
        assign(system.getComponent("VariableCapacitor_C1")->y(), {0.25, 0.5});

        success *= monitorsMatch(system,
                                 0.5,
                                 "t,Bus_1_v[1],Bus_1_v[2],LoadZ_LD1_i,VariableCapacitor_C1_i",
                                 {0.5, 1.0, 2.0, 3.0, 0.5});

        return success.report(__func__);
      }

      /// The same registry parses, initializes and builds a user model before its source.
      TestOutcome registry()
      {
        TestStatus success    = true;
        success              *= throws<std::invalid_argument>([]
                                                 { EMT::ComponentRegistry<double, size_t>::instance().add<CapacitorT>(); });
        auto       model      = json::parse(CASE);
        const auto capacitor  = json::parse(R"({
          "class":"VariableCapacitor", "id":"C1",
          "ports":{"bus":[1, 2], "u":8}, "params":{"num_phases":1}
        })");
        auto&      devices    = model["devices"];
        devices.insert(devices.begin(), capacitor);
        model["signals"] = json::parse(R"([{"name":"current","signal_id":8}])");
        std::istringstream input(model.dump());
        auto               data  = EMT::parseSystemModelData(input);
        auto               state = json::parse(R"({
          "buses":{"1":{"v":[2.0,0.0]}},
          "devices":{"C1":{"u":[0.0],"c":[0.0]},"LD1":{"i":[0.0]}}
        })");
        EMT::applyState(state, data);
        success *= initializes(data);

        // Reject an empty state, a missing open output and a mismatched input.
        const auto rejected = [&]
        {
          return throws<std::invalid_argument>([&]
                                               { EMT::applyState(state, data); });
        };
        auto& values  = state["devices"]["C1"];
        values        = json::object();
        success      *= rejected();
        values["u"]   = {0.0};
        success      *= rejected();
        values["c"]   = {0.0};
        values["u"]   = {0.5};
        success      *= rejected();
        success      *= initializes(data);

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
        model["devices"].push_back(json::parse(R"({
          "class": "LineDistributed", "id": "L1", "ports": {"bus1": [1, 1], "bus2": [1, 2]},
          "params": {"num_phases": 1, "num_conductors": 1, "conductors": [1], "Yc": {"D": [[1.0]]},
                     "tau": [1, 0.5], "H": [{"D": [[0.75]]}, {"D": [[0.25]]}]}
        })"));
        std::istringstream input(model.dump());
        const auto         data   = EMT::parseSystemModelData(input);
        const auto&        bus    = data.bus.at(0);
        const auto         load   = EMT::componentData<LoadZDataT>(data.device.at(0));
        const auto         source = EMT::componentData<EMT::VoltageSourceData<double, size_t>>(data.device.at(1));

        success              *= isEqual(data.freq_base, 60.0) && isEqual(data.va_base, 1.0e6);
        success              *= bus.bus_id == 1 && bus.monitored_variables.empty();
        success              *= load.monitored_variables.empty();
        success              *= load.label() == "LoadZ_LD1";
        const auto& terminal  = load.buses.at(EMT::LoadZBuses::bus);
        success              *= terminal.number == 1 && terminal.phases == std::vector<size_t>{2};
        success              *= load.signal_outputs.at(EMT::LoadZSignalOutputs::i) == 8;
        success              *= std::get<VectorFitData>(load.parameters.at(EMT::LoadZParameters::Z)).E == EMT::Matrix<double>{{0.25}};

        const auto& modes  = std::get<std::vector<VectorFitData>>(data.device.at(2).parameters.at("H"));
        success           *= modes.size() == 2 && modes[0].D == EMT::Matrix<double>{{0.75}} && modes[1].D == EMT::Matrix<double>{{0.25}};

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
            {"/devices/2/params/H/1/F", 1.0},
            {"/devices/2/params/H/1", nullptr},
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
        auto               data = EMT::parseSystemModelData(input);
        EMT::applyState(state, data);
        success *= EMT::applyMonitors({{"VoltageSource", {{"VS", {"u", "i"}}}},
                                       {"LineLumped", {{"L", {"i12"}}}}},
                                      data);

        // Read the source current in phase order and the line currents in conductor order.
        auto source_reader = makeCapacitorData("C1", constant({3.0}), constant({9.0}));
        auto line_reader   = makeCapacitorData("C2", constant({1.0, 2.0}), constant({1.0, 4.0}));

        source_reader.buses[EMT::VariableCapacitorBuses::bus].phases = {2};
        source_reader.signal_inputs[SignalInputs::u]                 = 7;
        line_reader.signal_inputs[SignalInputs::u]                   = 8;

        SystemT system(withCapacitors(data, {source_reader, line_reader}));
        success *= system.allocate() == 0;
        success *= system.initialize() == 0;

        // The monitors read the current state, including both parallel conductors.
        assign(system.getComponent("VoltageSource_VS")->y(), {2.5, -3.25});
        assign(system.getComponent("LineLumped_L")->y(), {-1.5, 2.25});
        success *= monitorsMatch(system,
                                 0.0,
                                 "t,VoltageSource_VS_u,VoltageSource_VS_i,"
                                 "LineLumped_L_i12[1],LineLumped_L_i12[2]",
                                 {0.0, 2.5, -3.25, -1.5, 2.25});
        success *= jacobianMatchesResidual(system);

        return success.report(__func__);
      }

      /// A state file gives each bus and device its initial values, and a rejected one changes nothing.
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
        auto               data = EMT::parseSystemModelData(case_input);
        EMT::applyState(state_input, data);

        const auto applied = [&data]
        {
          const auto& v = data.bus[0].initial_values.at(EMT::BusInitialValues::v);
          const auto& i = data.device[0].initial_values.at("i");
          return v.matches(constant({1.0, 2.0})) && i.matches({.omega = std::numbers::pi, .values = {{3.0, 4.0}}});
        };
        success *= applied();

        // Streaming and in-memory readers enforce the same per-record state schema.
        const auto read_groups = [](const json& state)
        {
          std::ofstream("reader.state.json") << state;
          EMT::CaseReader reader("reader.case.json", "reader.state.json");
          const auto      selected = reader.selectBuses({1});
          if (selected.size() != 1 || selected.front().bus_id != 1)
            return false;
          SystemDataT group;
          if (!reader.readBuses(group) || group.bus.size() != 1 || !group.bus.front().initial_values.at(EMT::BusInitialValues::v).matches(constant({1., 2.})))
            return false;
          if (!reader.read(group) || group.device.size() != 1 || !group.device.front().initial_values.at("i").matches({.omega = std::numbers::pi, .values = {{3., 4.}}}))
            return false;
          return !reader.read(group);
        };
        std::ofstream("reader.case.json") << CASE;
        success *= read_groups(json::parse(STATE));

        // Cross a refill in a quoted value, then seek back to the bus state.
        auto padded            = json::parse(STATE);
        padded["description"]  = std::string(70000, '"');
        success               *= read_groups(padded);

        const std::vector<std::pair<const char*, json>> invalid_entries{
            {"/frequency", 0.0},
            {"/buses/1", json::object()},
            {"/buses/2", {{"v", {5.0}}}},
            {"/devices", {{"LD2", {{"i", {5.0}}}}}},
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
                            { read_groups(invalid); });
          invalid                             = json::parse(STATE);
          invalid["buses"]["1"]["v"]          = {5.0, 6.0};
          invalid[json::json_pointer(entry)]  = value;
          success                            *= throws([&]
                            { EMT::applyState(invalid, data); });
        }
        std::filesystem::remove("reader.case.json");
        std::filesystem::remove("reader.state.json");
        auto no_frequency = json::parse(STATE);
        no_frequency.erase("frequency");
        success *= throws([&]
                          { EMT::applyState(no_frequency, data); });
        success *= applied();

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

      /// Variable capacitor at bus 1 with one phase per entry of the command `u`
      static CapacitorDataT makeCapacitorData(const char* id, const InitialValue& u, const InitialValue& c)
      {
        CapacitorDataT data;
        data.device_class          = "VariableCapacitor";
        data.disambiguation_string = id;
        data.parameters            = {{EMT::VariableCapacitorParameters::num_phases, u.values.size()}};
        data.buses                 = {{EMT::VariableCapacitorBuses::bus, {1, {}}}};
        data.initial_values        = {{EMT::VariableCapacitorInitialValues::u, u}, {EMT::VariableCapacitorInitialValues::c, c}};
        return data;
      }
    };
  } // namespace Testing
} // namespace GridKit
