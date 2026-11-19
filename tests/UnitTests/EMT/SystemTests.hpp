/**
 * @file SystemTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT system: case input, states, tolerances, tags, monitors and connections.
 */

#pragma once

#include <limits>
#include <span>
#include <stdexcept>
#include <string_view>
#include <utility>
#include <vector>

#include <nlohmann/json.hpp>

#include <GridKit/Model/EMT/ComponentImpl.hpp>
#include <GridKit/Model/EMT/ComponentLibrary.hpp>

#include "SystemCases.hpp"

namespace GridKit
{
  namespace Testing
  {
    class SystemTests : private SystemCases
    {
      using LoadZT     = EMT::LoadZ<RealT, IdxT>;
      using VectorFitT = EMT::VectorFit<RealT, IdxT>;

    public:
      /// Loads of impedance 0.25 s and 4/s on a single-phase bus, which resonate at 4 rad/s
      TestOutcome sinusoidalState()
      {
        TestStatus success = true;

        constexpr const char* CASE = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 1, "kv": 1.0}}],
          "devices": [{"class": "LoadZ", "id": "L1", "buses": {"bus": 1}, "params": {"N": 1, "Z": {"E": [[0.25]]}}},
                      {"class": "LoadZ", "id": "C1", "buses": {"bus": 1},
                       "params": {"N": 1, "Z": {"poles": [[0.0, 0.0]], "residues": [[[[4.0, 0.0]]]]}}}]
        })";

        // Current 1 + j through the inductance and back through the capacitance
        auto state         = nlohmann::json::parse(R"({
          "buses": {"1": {"v": [[1.0, -1.0]]}},
          "devices": {"L1": {"i": [[1.0, 1.0]]}, "C1": {"i": [[-1.0, -1.0]]}}
        })");
        state["frequency"] = FREQUENCY;

        const auto system = makeSystem(CASE, state);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        auto& bus         = system->bus("1");
        auto& inductance  = system->device<LoadZT>("L1");
        auto& capacitance = system->device<LoadZT>("C1");
        auto& memory      = capacitance.submodel(EMT::LoadZSubmodels::z);

        // The value is the real part, and the derivative is minus the angular frequency times the imaginary part
        success *= rowsEqual(bus.y(EMT::BusInternalVariables::v), {1.0});
        success *= rowsEqual(bus.yp(EMT::BusInternalVariables::v), {4.0});
        success *= rowsEqual(inductance.y(EMT::LoadZInternalVariables::i), {1.0});
        success *= rowsEqual(inductance.yp(EMT::LoadZInternalVariables::i), {-4.0});
        success *= rowsEqual(memory.y(EMT::VectorFitInternalVariables::w), {-0.25});
        success *= rowsEqual(memory.yp(EMT::VectorFitInternalVariables::w), {-1.0});

        // The state is the steady state of the case
        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(bus.getResidual(EMT::BusInternalVariables::v), {0.0});
        success *= rowsEqual(inductance.getResidual(EMT::LoadZInternalVariables::i), {0.0});
        success *= rowsEqual(capacitance.getResidual(EMT::LoadZInternalVariables::i), {0.0});
        success *= rowsEqual(memory.getResidual(EMT::VectorFitInternalVariables::w), {0.0});

        memory.y(EMT::VectorFitInternalVariables::w)[0]  = 12.0;
        success                                         *= system->initialize() == 0;
        success                                         *= rowsEqual(memory.y(EMT::VectorFitInternalVariables::w), {-0.25});

        auto invalid                        = state;
        invalid["devices"]["C1"]["z"]["w"]  = {{-0.25, 0.25}};
        success                            *= rejectedState(CASE, invalid);
        invalid                             = state;
        invalid["buses"]["1"]["v"][0]       = {1.0, -1.0, 0.0};
        success                            *= rejectedState(CASE, invalid);
        invalid                             = state;
        invalid["buses"]["1"]["v"][0][1]    = 1.0;
        success                            *= failsInitialization(CASE, invalid);
        state.erase("frequency");
        success *= rejectedState(CASE, state);
        for (const RealT frequency : {0.0, -FREQUENCY, std::numeric_limits<RealT>::infinity()})
        {
          state["frequency"]  = frequency;
          success            *= rejectedState(CASE, state);
        }

        return success.report(__func__);
      }

      /// All case entries and all declared values are required, including zeros.
      TestOutcome initialValues()
      {
        TestStatus success = true;

        const auto system  = makeSystem(ADMITTANCE_CASE);
        success           *= system && system->initialize() != 0;

        const auto state  = nlohmann::json::parse(R"({
          "buses": {"1": {"v": [0.0]}},
          "devices": {"Y1": {"u": [0.0], "y": [0.0]}}
        })");
        success          *= makeSystem(ADMITTANCE_CASE, state) != nullptr;
        for (const auto* name : {"u", "y"})
        {
          auto missing = state;
          missing["devices"]["Y1"].erase(name);
          success *= rejectedState(ADMITTANCE_CASE, missing);
        }
        auto invalid                   = state;
        invalid["devices"]["Y1"]["w"]  = {0.0};
        success                       *= rejectedState(ADMITTANCE_CASE, invalid);
        invalid                        = state;
        invalid["devices"]["Y2"]       = invalid["devices"]["Y1"];
        success                       *= rejectedState(ADMITTANCE_CASE, invalid);
        invalid["devices"].erase("Y1");
        success *= rejectedState(ADMITTANCE_CASE, invalid);
        invalid  = state;
        invalid["buses"]["1"].erase("v");
        success                    *= rejectedState(ADMITTANCE_CASE, invalid);
        invalid                     = state;
        invalid["buses"]["1"]["v"]  = {0.0, 0.0};
        std::istringstream input(ADMITTANCE_CASE);
        auto               data = EMT::parseSystemModelData(input);
        EMT::applyState(invalid, data);
        success *= throws<std::invalid_argument>([&]
                                                 { SystemT system(data); });

        invalid                        = state;
        invalid["devices"]["Y1"]["u"]  = {std::numeric_limits<RealT>::quiet_NaN()};
        success                       *= rejectedState(ADMITTANCE_CASE, invalid);
        invalid["devices"]["Y1"]["u"]  = {false};
        success                       *= rejectedState(ADMITTANCE_CASE, invalid);

        // The operator is consistent, but its imaginary current has no return path.
        invalid                        = state;
        invalid["frequency"]           = FREQUENCY;
        invalid["buses"]["1"]["v"]     = {{0.0, 2.0}};
        invalid["devices"]["Y1"]["u"]  = {{0.0, 2.0}};
        invalid["devices"]["Y1"]["y"]  = {{0.0, 1.0}};
        success                       *= failsInitialization(ADMITTANCE_CASE, invalid);

        auto reader = nlohmann::json::parse(ADMITTANCE_CASE);
        reader["devices"][0].erase("outputs");
        success                       *= makeSystem(reader.dump().c_str(), invalid) != nullptr;
        invalid["devices"]["Y1"]["y"]  = {{0.0, -1.0}};
        success                       *= failsInitialization(reader.dump().c_str(), invalid);

        // The voltage and input agree at the initial instant but have different frequencies.
        invalid["buses"]["1"]["v"]     = {{2.0, 0.0}};
        invalid["devices"]["Y1"]["u"]  = {2.0};
        invalid["devices"]["Y1"]["y"]  = {1.0};
        success                       *= failsInitialization(reader.dump().c_str(), invalid);

        return success.report(__func__);
      }

      /// A rejected state leaves the previous operating point intact.
      TestOutcome replaceState()
      {
        TestStatus         success = true;
        std::istringstream input(ADMITTANCE_CASE);
        auto               data = EMT::parseSystemModelData(input);

        auto state = nlohmann::json::parse(R"({
          "buses": {"1": {"v": [0.0]}},
          "devices": {"Y1": {"u": [0.0], "y": [0.0]}}
        })");

        auto invalid               = state;
        invalid["buses"]["1"]["v"] = {2.0};
        invalid["devices"]["Y1"].erase("y");
        success *= throws<std::invalid_argument>([&]
                                                 { EMT::applyState(invalid, data); });
        success *= !data.has_state && data.buses.front().initial_values.empty();
        EMT::applyState(state, data);
        success *= throws<std::invalid_argument>([&]
                                                 { EMT::applyState(invalid, data); });
        SystemT system(data);
        success *= data.has_state && system.allocate() == 0 && system.initialize() == 0;

        return success.report(__func__);
      }

      /// Use the final connections, including their phase order, to evaluate the current.
      TestOutcome connectedState()
      {
        TestStatus success = true;

        constexpr const char* CASE = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 2, "kv": 115.0}}],
          "devices": [{"class": "VectorFit", "id": "Y1", "inputs": {"u": 1}, "outputs": {"y": 1},
                       "params": {"D": [[100.0, -100.0], [-100.0, 100.0]]}},
                      {"class": "VectorFit", "id": "Y2", "inputs": {"u": 1}, "outputs": {"y": 1},
                       "params": {"D": [[-100.0, 100.0], [100.0, -100.0]]}}]
        })";

        auto state = nlohmann::json::parse(R"({
          "frequency": 60.0,
          "buses": {"1": {"v": [[0.0, 2.0], [0.0, 1.0]]}},
          "devices": {"Y1": {"u": [[0.0, 1.0], [0.0, 2.0]], "y": [[0.0, -100.0], [0.0, 100.0]]},
                      "Y2": {"u": [[0.0, 2.0], [0.0, 1.0]], "y": [[0.0, -100.0], [0.0, 100.0]]}}
        })");

        std::istringstream input(CASE);
        auto               data = EMT::parseSystemModelData(input);
        EMT::applyState(state, data);
        SystemT system(data);
        auto&   fit  = system.device("Y1");
        success     *= fit.connectInput(EMT::VectorFitInputs::u, system.bus("1"), {1, 0}) == 0;
        success     *= fit.connectOutput(EMT::VectorFitOutputs::y, system.bus("1"), {1, 0}) == 0;
        success     *= system.allocate() == 0 && system.initialize() == 0;

        // The voltage discrepancy is within tolerance, but the imaginary current is 5 mA.
        auto single = nlohmann::json::parse(CASE);
        single["devices"].erase(1);
        state["devices"].erase("Y2");
        state["buses"]["1"]["v"]     = {{0.0, 100000.0}, {0.0, 100000.00005}};
        state["devices"]["Y1"]["u"]  = {{0.0, 100000.0}, {0.0, 100000.0}};
        state["devices"]["Y1"]["y"]  = {{0.0, 0.0}, {0.0, 0.0}};
        success                     *= failsInitialization(single.dump().c_str(), state);

        // Each imaginary current is below the absolute tolerance. Their sum exceeds it.
        auto parallel = nlohmann::json::parse(ADMITTANCE_CASE);
        auto second   = parallel["devices"][0];
        second["id"]  = "Y2";
        parallel["devices"].push_back(second);
        state    = nlohmann::json::parse(R"({
          "frequency": 60.0,
          "buses": {"1": {"v": [[0.0, 1.5e-9]]}},
          "devices": {"Y1": {"u": [[0.0, 1.5e-9]], "y": [[0.0, 0.0]]},
                      "Y2": {"u": [[0.0, 1.5e-9]], "y": [[0.0, 0.0]]}}
        })");
        success *= failsInitialization(parallel.dump().c_str(), state);

        return success.report(__func__);
      }

      /// Roundoff in the pole equation scales with the input in SI units.
      TestOutcome poleResidual()
      {
        TestStatus success = true;

        constexpr const char* CASE = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 1, "kv": 1.0}}],
          "devices": [{"class": "VectorFit", "id": "G",
                       "params": {"poles": [[-7.0, 0.0]], "residues": [[[[7.0, 0.0]]]]}}]
        })";

        const auto state  = nlohmann::json::parse(R"({
          "buses": {"1": {"v": [0.0]}},
          "devices": {"G": {"u": [1000000000.01], "y": [1000000000.01]}}
        })");
        success          *= makeSystem(CASE, state) != nullptr;

        return success.report(__func__);
      }

      /// A constant signal drives an operator whose memory is read by a second operator.
      TestOutcome constantState()
      {
        TestStatus success = true;

        // "1.v" names the memory of device 1. A bare 1 names the bus.
        constexpr const char* CASE = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 1, "kv": 1.0}}],
          "devices": [{"class": "VectorFit", "id": "Y2", "inputs": {"u": "1.v"}, "params": {"D": [[2.0]]}},
                      {"class": "VectorFit", "id": "1", "inputs": {"u": "S.s"}, "outputs": {"y": 1},
                       "params": {"D": [[1.0]], "poles": [[-1.0, 2.0], [-1.0, -2.0]],
                                  "residues": [[[[1.0, 0.5], [1.0, -0.5]]]]}},
                      {"class": "Signal", "id": "S", "params": {"N": 1, "constant": true}},
                      {"class": "LoadZ", "id": "LD1", "buses": {"bus": 1}, "params": {"N": 1, "Z": {"D": [[2.0]]}}}]
        })";

        auto state = nlohmann::json::parse(R"({
          "buses": {"1": {"v": [1.0]}},
          "devices": {"S": {"s": [0.5]}, "LD1": {"i": [-0.5]},
                      "1": {"u": [0.5], "y": [0.5]}, "Y2": {"u": [0.2], "y": [0.4]}}
        })");

        const auto system  = makeSystem(CASE, state);
        success           *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }
        auto& fit  = system->device<VectorFitT>("1");
        success   *= rowsEqual(fit.y(EMT::VectorFitInternalVariables::w), {0.1});
        success   *= rowsEqual(fit.y(EMT::VectorFitInternalVariables::v), {0.2});
        success   *= rowsEqual(fit.yp(EMT::VectorFitInternalVariables::w), {0.0});
        success   *= rowsEqual(fit.yp(EMT::VectorFitInternalVariables::v), {0.0});

        state["devices"]["Y2"]      = {{"u", {0.3}}, {"y", {0.6}}};
        success                    *= failsInitialization(CASE, state);
        state["devices"]["Y2"]      = {{"u", {0.2}}, {"y", {0.4}}};
        state["frequency"]          = FREQUENCY;
        state["devices"]["S"]["s"]  = {{0.5, 0.0}};
        success                    *= failsInitialization(CASE, state);

        return success.report(__func__);
      }

      /// Reject invalid system bases, indices, model entries and connections
      TestOutcome invalidInput()
      {
        TestStatus success = true;

        constexpr const char* UNKNOWN_PARAMETER = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 1, "kv": 1.0}}],
          "devices": [{"class": "LoadZ", "id": "LD1", "buses": {"bus": 1}, "params": {"N": 1, "R": 1.0}}]
        })";

        constexpr const char* UNKNOWN_BUS = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 1, "kv": 1.0}}],
          "devices": [{"class": "LoadZ", "id": "LD1", "buses": {"bus": 1, "bus2": 1}, "params": {"N": 1}}]
        })";

        constexpr const char* MISSING_BUS = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 1, "kv": 1.0}}],
          "devices": [{"class": "LoadZ", "id": "LD1", "buses": {}, "params": {"N": 1}}]
        })";

        constexpr const char* UNKNOWN_MONITOR = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 1, "kv": 1.0}}],
          "devices": [{"class": "LoadZ", "id": "LD1", "buses": {"bus": 1}, "params": {"N": 1}, "mon": ["v"]}]
        })";

        success *= rejected(UNKNOWN_PARAMETER);
        success *= rejected(UNKNOWN_BUS);
        success *= rejected(MISSING_BUS);
        success *= rejected(UNKNOWN_MONITOR);

        for (const auto* path : {"/buses/0/number", "/devices/0/buses/bus", "/devices/0/params/N"})
        {
          auto invalid                                 = nlohmann::json::parse(LOAD_CASE);
          invalid[nlohmann::json::json_pointer{path}]  = 1.9;
          success                                     *= rejected(invalid.dump().c_str());
        }
        for (const auto* base : {"freq_base", "va_base"})
        {
          auto invalid             = nlohmann::json::parse(LOAD_CASE);
          invalid["params"][base]  = 0.0;
          success                 *= makeSystem(invalid.dump().c_str()) == nullptr;
        }

        return success.report(__func__);
      }

      /// Bus voltage at its base voltage, load current at the power base, and memory state at the current over its pole
      TestOutcome absoluteTolerances()
      {
        TestStatus success = true;

        const auto system = makeSystem(LOAD_CASE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        constexpr RealT REL_TOL = 1.0e-3;

        auto& load = system->device<LoadZT>("LD1");

        success *= system->setAbsoluteTolerance(REL_TOL) == 0;
        success *= rowsEqual(system->bus("1").absoluteTolerance(EMT::BusInternalVariables::v), {1.0});
        success *= rowsEqual(load.absoluteTolerance(EMT::LoadZInternalVariables::i), {1.0});
        success *= rowsEqual(load.submodel(EMT::LoadZSubmodels::z).absoluteTolerance(EMT::VectorFitInternalVariables::w), {0.25});

        // An input that the case leaves out reads a signal at the relative tolerance, whose block follows the operator
        constexpr const char* OPERATOR_CASE = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 1, "kv": 1.0}}],
          "devices": [{"class": "VectorFit", "id": "Y1", "outputs": {"y": 1},
                       "params": {"D": [[0.5]], "poles": [[-4.0, 0.0]], "residues": [[[[8.0, 0.0]]]]}}]
        })";

        const auto operators = makeSystem(OPERATOR_CASE);

        success *= operators != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        success *= operators->setAbsoluteTolerance(REL_TOL) == 0;
        success *= rowsEqual(operators->device<VectorFitT>("Y1").absoluteTolerance(EMT::VectorFitInternalVariables::w), {2.5e-4});

        // LD1.i drives Y1, whose memory state drives Y2, in either device order.
        auto  data                = nlohmann::json::parse(OPERATOR_CASE);
        auto& devices             = data["devices"];
        devices[0]["inputs"]["u"] = "LD1.i";
        devices.push_back(nlohmann::json::parse(LOAD_CASE)["devices"][0]);
        auto second           = devices[0];
        second["id"]          = "Y2";
        second["inputs"]["u"] = "Y1.w";
        devices.push_back(second);

        constexpr auto MEMORY = EMT::VectorFitInternalVariables::w;
        for (int order = 0; order < 2; ++order)
        {
          const auto chain  = makeSystem(data.dump().c_str());
          success          *= chain && chain->setAbsoluteTolerance(REL_TOL) == 0
                     && rowsEqual(chain->device<VectorFitT>("Y1").absoluteTolerance(MEMORY), {0.25})
                     && rowsEqual(chain->device<VectorFitT>("Y2").absoluteTolerance(MEMORY), {0.0625});
          std::swap(devices[0], devices[2]);
        }

        // A cycle has no independent scale.
        devices[0]["inputs"]["u"]  = "Y2.w";
        const auto cycle           = makeSystem(data.dump().c_str());
        success                   *= cycle && cycle->setAbsoluteTolerance(REL_TOL) == 0
                   && rowsEqual(cycle->device<VectorFitT>("Y1").absoluteTolerance(MEMORY), {REL_TOL})
                   && rowsEqual(cycle->device<VectorFitT>("Y2").absoluteTolerance(MEMORY), {REL_TOL});

        return success.report(__func__);
      }

      /// A variable is differential when the residual of any model depends on its derivative
      TestOutcome differentialVariables()
      {
        TestStatus success = true;

        // Load with a capacitor of 0.25 F at its bus, an operator of the bus voltage
        constexpr const char* CASE = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 1, "kv": 1.0}}],
          "devices": [{"class": "LoadZ", "id": "LD1", "buses": {"bus": 1},
                       "params": {"N": 1, "Z": {"D": [[2.0]], "poles": [[-4.0, 0.0]], "residues": [[[[8.0, 0.0]]]]}}},
                      {"class": "VectorFit", "id": "C1", "inputs": {"u": 1}, "outputs": {"y": 1}, "params": {"E": [[0.25]]}}]
        })";

        const auto system = makeSystem(CASE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        // Tag of the first entry of a variable, at its index in the system vector
        const auto tagged = [&system](std::span<RealT> values) -> bool
        {
          return system->tag()[static_cast<size_t>(values.data() - system->y().getData())];
        };

        auto& load = system->device<LoadZT>("LD1");

        success *= system->tagDifferentiable() == 0;
        success *= tagged(system->bus("1").y(EMT::BusInternalVariables::v));
        success *= !tagged(load.y(EMT::LoadZInternalVariables::i));
        success *= tagged(load.submodel(EMT::LoadZSubmodels::z).y(EMT::VectorFitInternalVariables::w));

        // C1 injects the first voltage derivative into the second bus row.
        // M1 reads the second voltage derivative only for a monitor.
        constexpr const char* PHASE_CASE  = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 2, "kv": 1.0}}],
          "devices": [{"class": "VectorFit", "id": "C1", "inputs": {"u": 1}, "outputs": {"y": 1},
                       "params": {"E": [[0.0, 0.0], [0.25, 0.0]]}},
                      {"class": "VectorFit", "id": "M1", "inputs": {"u": 1}, "mon": ["y"],
                       "params": {"E": [[0.0, 0.5]]}}]
        })";
        const auto            phases      = makeSystem(PHASE_CASE);
        success                          *= phases != nullptr;
        if (phases)
        {
          success *= phases->tagDifferentiable() == 0;
          success *= phases->tag() == std::vector<bool>{true, false};
        }

        return success.report(__func__);
      }

      /// A monitor is an internal variable or an output, of a device or of one of its submodels
      TestOutcome monitors()
      {
        TestStatus success = true;

        auto monitored                 = nlohmann::json::parse(LOAD_CASE);
        monitored["devices"][0]["mon"] = {"i", "z.w", "z.y"};
        const auto system              = makeSystem(monitored.dump().c_str());

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        setLoadVariables(*system);
        // The output of the impedance is 2 i + 8 w
        auto& z  = system->device<LoadZT>("LD1").submodel(EMT::LoadZSubmodels::z);
        success *= z.outputSize(EMT::VectorFitOutputs::y) == 1;
        success *= z.evaluateOutputs() == 0;
        success *= rowsEqual(z.getOutput(EMT::VectorFitOutputs::y), {1.0});
        success *= system->monitoring();

        // A name that the model or its submodel does not have is rejected
        const auto rejects = [](const char* section, const char* name)
        {
          auto unknown = nlohmann::json::parse(LOAD_CASE);
          if (std::string_view{section} == "mon")
          {
            unknown["devices"][0][section] = {name};
          }
          else
          {
            unknown["devices"][0][section][name] = 1;
          }
          return rejected(unknown.dump().c_str());
        };
        success *= rejects("mon", "y");
        success *= rejects("mon", "z.i");
        success *= rejects("mon", "q.y");
        success *= rejects("inputs", "u");
        success *= rejects("outputs", "y");

        return success.report(__func__);
      }

      /// An input that the case leaves out reads a constant signal that the state gives
      TestOutcome unconnectedInput()
      {
        TestStatus success = true;

        auto unconnected = nlohmann::json::parse(ADMITTANCE_CASE);
        unconnected["devices"][0].erase("inputs");
        const auto system = makeSystem(unconnected.dump().c_str());

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        // The bus voltage and the signal of the input
        constexpr IdxT SIGNAL = 1;

        auto& admittance                                       = system->device<VectorFitT>("Y1");
        system->input(admittance, EMT::VectorFitInputs::u)[0]  = 0.25;
        success                                               *= system->size() == 2;
        success                                               *= rowsEqual(system->input(admittance, EMT::VectorFitInputs::u), {0.25});
        success                                               *= system->tagDifferentiable() == 0;
        success                                               *= system->tag()[SIGNAL];

        // The residual of a constant signal is minus its derivative
        system->yp().getData()[SIGNAL]  = 0.5;
        success                        *= system->evaluateResidual() == 0;
        success                        *= rowsEqual(system->bus("1").getResidual(EMT::BusInternalVariables::v), {0.125});
        success                        *= isEqual(system->getResidual().getData()[SIGNAL], -0.5);
        success                        *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, kTol);

        unconnected["devices"][0].erase("outputs");
        auto       state        = nlohmann::json::parse(R"({"buses": {"1": {"v": [0.0]}}, "devices": {"Y1": {"u": [0.25], "y": [0.125]}}})");
        const auto initialized  = makeSystem(unconnected.dump().c_str(), state);
        success                *= initialized && rowsEqual(initialized->input(initialized->device("Y1"), EMT::VectorFitInputs::u), {0.25});

        state["frequency"]      = FREQUENCY;
        state["devices"]["Y1"]  = {{"u", {{0.25, 0.0}}}, {"y", {{0.125, 0.0}}}};
        success                *= failsInitialization(unconnected.dump().c_str(), state);

        return success.report(__func__);
      }

      /// An input reads a variable of a device that the case lists after it, in place
      TestOutcome variableReference()
      {
        TestStatus success = true;

        static constexpr const char* READER = R"({"class": "VectorFit", "id": "Y1", "inputs": {"u": "LD1.i"}, "outputs": {"y": 1},
                                                  "params": {"D": [[0.5]]}})";

        auto read = nlohmann::json::parse(LOAD_CASE);
        read["devices"].insert(read["devices"].begin(), nlohmann::json::parse(READER));

        const auto system = makeSystem(read.dump().c_str());

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        setLoadVariables(*system);
        // The bus voltage, the load current and its memory state: the reader adds no variable.
        // The bus collects the load current and half of it again from the reader.
        success *= system->size() == 3;
        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(system->bus("1").getResidual(EMT::BusInternalVariables::v), {-0.75});
        success *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, kTol);

        // An input reads a device or a bus that the case has, and a variable or an output that it has
        const auto rejects = [&read](const char* reference)
        {
          auto unknown                         = read;
          unknown["devices"][0]["inputs"]["u"] = reference;
          return rejected(unknown.dump().c_str());
        };
        success *= rejects("LD2.i");
        success *= rejects("LD1.q");
        success *= rejects("2");

        // Only an input reads an output
        auto bus                           = read;
        bus["devices"][1]["buses"]["bus"]  = "Y1.y";
        success                           *= rejected(bus.dump().c_str());

        // A bus and an output name a bus
        bus["devices"][1]["buses"]["bus"]     = "LD1.i";
        success                              *= rejected(bus.dump().c_str());
        auto output                           = read;
        output["devices"][0]["outputs"]["y"]  = "LD1.i";
        success                              *= rejected(output.dump().c_str());

        return success.report(__func__);
      }

      /// Two inputs read the output of an operator through the one signal that follows it
      TestOutcome outputReference()
      {
        TestStatus success = true;

        static constexpr const char* CASE = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 1, "kv": 1.0}}],
          "devices": [{"class": "VectorFit", "id": "Y2", "inputs": {"u": "Y1.y"}, "outputs": {"y": 1}, "params": {"D": [[4.0]]}},
                      {"class": "VectorFit", "id": "Y3", "inputs": {"u": "Y1.y"}, "outputs": {"y": 1}, "params": {"D": [[1.0]]}},
                      {"class": "VectorFit", "id": "Y1", "inputs": {"u": 1}, "params": {"D": [[0.5]]}}]
        })";

        const auto system = makeSystem(CASE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        constexpr RealT REL_TOL = 1.0e-3;

        // The bus voltage and the signal of `Y1.y`, which both readers share
        constexpr IdxT SIGNAL  = 1;
        success               *= system->size() == 2;

        auto& followed                                                   = system->device<VectorFitT>("Y1");
        system->bus("1").y(EMT::BusInternalVariables::v)[0]              = 2.0;
        system->output(followed, EMT::VectorFitOutputs::y)[0]            = 0.5;
        system->outputDerivative(followed, EMT::VectorFitOutputs::y)[0]  = -1.0;
        success                                                         *= rowsEqual(system->output(followed, EMT::VectorFitOutputs::y), {0.5});
        success                                                         *= rowsEqual(system->outputDerivative(followed, EMT::VectorFitOutputs::y), {-1.0});
        success                                                         *= system->tagDifferentiable() == 0;
        success                                                         *= !system->tag()[SIGNAL];

        // The signal is 0.5 and the output it follows is 1, and the readers add 4 + 1 times the signal to the bus
        success *= system->evaluateResidual() == 0;
        success *= isEqual(system->getResidual().getData()[SIGNAL], 0.5);
        success *= rowsEqual(system->bus("1").getResidual(EMT::BusInternalVariables::v), {2.5});
        success *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, kTol);

        // A signal takes the tolerance of the output it follows, here the relative tolerance
        success *= system->setAbsoluteTolerance(REL_TOL) == 0;
        success *= isEqual(system->absoluteTolerance().getData()[SIGNAL], REL_TOL);

        // A reader with nonzero E uses the derivative of the shared signal.
        auto derivative                          = nlohmann::json::parse(CASE);
        derivative["devices"][0]["params"]["E"]  = {{0.25}};
        const auto differentiated                = makeSystem(derivative.dump().c_str());
        success                                 *= differentiated && differentiated->tagDifferentiable() == 0
                   && differentiated->tag()[SIGNAL]
                   && jacobianMatchesResidual(*differentiated, ZERO<RealT>, ALPHA, kTol);

        // Both readers supply the same input as their producer, in either device order.
        auto balanced                         = nlohmann::json::parse(CASE);
        balanced["devices"][1]["params"]["D"] = {{-4.0}};
        auto state                            = nlohmann::json::parse(R"({
          "buses": {"1": {"v": [[1.0, 0.5]]}},
          "devices": {"Y1": {"u": [[1.0, 0.5]], "y": [[0.5, 0.25]]},
                      "Y2": {"u": [[0.5, 0.25]], "y": [[2.0, 1.0]]},
                      "Y3": {"u": [[0.5, 0.25]], "y": [[-2.0, -1.0]]}}
        })");
        state["frequency"]                    = FREQUENCY;
        for (int order = 0; order < 2; ++order)
        {
          const auto initialized  = makeSystem(balanced.dump().c_str(), state);
          success                *= initialized && rowsEqual(initialized->output(initialized->device("Y1"), EMT::VectorFitOutputs::y), {0.5})
                     && rowsEqual(initialized->outputDerivative(initialized->device("Y1"), EMT::VectorFitOutputs::y), {-1.0});
          std::swap(balanced["devices"][0], balanced["devices"][2]);
        }
        state["devices"]["Y1"]["u"]  = {{2.0, 0.5}};
        state["devices"]["Y1"]["y"]  = {{1.0, 0.25}};
        state["buses"]["1"]["v"]     = {{2.0, 0.5}};
        success                     *= failsInitialization(balanced.dump().c_str(), state);

        // An input fits the output it reads
        auto misfit                          = nlohmann::json::parse(CASE);
        misfit["devices"][0]["params"]["D"]  = {{4.0, 4.0}};
        success                             *= rejected(misfit.dump().c_str());

        // An output is added to one residual, whichever device the case lists first
        auto twice                           = nlohmann::json::parse(CASE);
        twice["devices"][2]["outputs"]["y"]  = 1;
        success                             *= rejected(twice.dump().c_str());
        std::swap(twice["devices"][0], twice["devices"][2]);
        success *= rejected(twice.dump().c_str());

        return success.report(__func__);
      }

      /// A layout is set once, and an absent submodel is an error
      TestOutcome layout()
      {
        TestStatus success = true;

        struct Probe final : EMT::Component<RealT, IdxT>
        {
          Model::ConfigurationChecks verify() const override
          {
            return Model::ConfigurationChecks("Probe");
          }

          void setLayoutTwice()
          {
            this->setLayout({1}, {}, {}, {});
            this->setLayout({1}, {}, {}, {});
          }

          void absentSubmodel()
          {
            this->submodel<Probe>(EMT::LoadZSubmodels::z);
          }
        };

        success *= throws<std::logic_error>([]
                                            { Probe{}.setLayoutTwice(); });
        success *= throws<std::invalid_argument>([]
                                                 { Probe{}.absentSubmodel(); });
        success *= throws<std::logic_error>([]
                                            {
                                              Probe probe;
                                              EMT::ComponentLibrary<RealT, IdxT>::visit(probe, [](auto&) {}); });

        return success.report(__func__);
      }

      /// Unit source behind a unit conductance on a single-phase bus, at time zero
      TestOutcome voltageSource()
      {
        TestStatus success = true;

        constexpr const char* CASE = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 1, "kv": 1.0}}],
          "devices": [{"class": "VoltageSource", "id": "VS1", "terminals": {"bus": 1},
                       "params": {"N": 1, "E": [1.0], "phi": [0.0], "omega": 1.0, "Y": {"D": [[1.0]]}}}]
        })";

        constexpr const char* STATE = R"({
          "buses": {"1": {"v": [1.0]}},
          "devices": {"VS1": {"u": [0.5], "i": [0.125]}}
        })";

        const auto system = makeSystem(CASE, STATE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        auto& source = system->device("VS1");

        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(system->bus("1").getResidual(EMT::BusInternalVariables::v), {0.125});
        success *= rowsEqual(source.getResidual(EMT::VoltageSourceInternalVariables::u), {std::numbers::sqrt2_v<RealT> - 1.5});
        success *= rowsEqual(source.getResidual(EMT::VoltageSourceInternalVariables::i), {0.375});
        success *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, kTol);

        // The admittance has the dimensions of the source
        auto misshaped                               = nlohmann::json::parse(CASE);
        misshaped["devices"][0]["params"]["Y"]["D"]  = {{1.0, 0.0}, {0.0, 1.0}};
        success                                     *= makeSystem(misshaped.dump().c_str(), "{}") == nullptr;

        return success.report(__func__);
      }

      /// Series resistance 1 and shunt conductance 0.5 between single-phase buses
      TestOutcome lineLumped()
      {
        TestStatus success = true;

        constexpr const char* CASE = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 1, "kv": 1.0}},
                    {"number": 2, "class": "Bus", "params": {"N": 1, "kv": 1.0}}],
          "devices": [{"class": "LineLumped", "id": "L1", "terminals": {"bus1": 1, "bus2": 2},
                       "params": {"N": 1, "K": 1, "conductors": [1], "dx": 2.0, "Zp": {"D": [[0.5]]}, "Yp": {"D": [[0.25]]}}}]
        })";

        constexpr const char* STATE = R"({
          "buses": {"1": {"v": [2.0]}, "2": {"v": [1.0]}},
          "devices": {"L1": {"i12": [0.5]}}
        })";

        const auto system = makeSystem(CASE, STATE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        auto& line = system->device<EMT::LineLumped<RealT, IdxT>>("L1");

        // Half of the shunt conductance, 0.25, draws from each bus
        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(system->bus("1").getResidual(EMT::BusInternalVariables::v), {-1.0});
        success *= rowsEqual(system->bus("2").getResidual(EMT::BusInternalVariables::v), {0.25});
        success *= rowsEqual(line.getResidual(EMT::LineLumpedInternalVariables::i12), {-0.5});
        success *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, kTol);

        // The shunt currents are the outputs of the shunt operators
        auto& y1  = line.submodel(EMT::LineLumpedSubmodels::y1);
        auto& y2  = line.submodel(EMT::LineLumpedSubmodels::y2);
        success  *= y1.evaluateOutputs() == 0 && y2.evaluateOutputs() == 0;
        success  *= rowsEqual(y1.getOutput(EMT::VectorFitOutputs::y), {-0.5});
        success  *= rowsEqual(y2.getOutput(EMT::VectorFitOutputs::y), {-0.25});

        // A line without a shunt admittance has no shunt operators
        auto series = nlohmann::json::parse(CASE);
        series["devices"][0]["params"].erase("Yp");
        const auto series_system = makeSystem(series.dump().c_str(), STATE);

        success *= series_system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        success *= series_system->size() == 3;
        success *= series_system->evaluateResidual() == 0;
        success *= rowsEqual(series_system->bus("1").getResidual(EMT::BusInternalVariables::v), {-0.5});
        success *= rowsEqual(series_system->bus("2").getResidual(EMT::BusInternalVariables::v), {0.5});
        success *= jacobianMatchesResidual(*series_system, ZERO<RealT>, ALPHA, kTol);
        success *= rejected(series.dump().c_str(), R"({"devices": {"L1": {"y1": {"w": []}}}})");

        return success.report(__func__);
      }

      /// Two conductors on one phase, each of series resistance 1 and shunt conductance 0.5
      TestOutcome bundledLineLumped()
      {
        TestStatus success = true;

        constexpr const char* CASE = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 1, "kv": 1.0}},
                    {"number": 2, "class": "Bus", "params": {"N": 1, "kv": 1.0}}],
          "devices": [{"class": "LineLumped", "id": "L1", "terminals": {"bus1": 1, "bus2": 2},
                       "params": {"N": 1, "K": 2, "conductors": [1, 1], "dx": 2.0,
                                  "Zp": {"D": [[0.5, 0.0], [0.0, 0.5]]}, "Yp": {"D": [[0.25, 0.0], [0.0, 0.25]]}}}]
        })";

        constexpr const char* STATE = R"({
          "buses": {"1": {"v": [2.0]}, "2": {"v": [1.0]}},
          "devices": {"L1": {"i12": [0.5, 0.25]}}
        })";

        const auto system = makeSystem(CASE, STATE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        auto& line = system->device("L1");

        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(system->bus("1").getResidual(EMT::BusInternalVariables::v), {-1.75});
        success *= rowsEqual(system->bus("2").getResidual(EMT::BusInternalVariables::v), {0.25});
        success *= rowsEqual(line.getResidual(EMT::LineLumpedInternalVariables::i12), {-0.5, -0.75});
        success *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, kTol);

        return success.report(__func__);
      }

      /// A line whose conductors or operators do not match its phase and conductor counts fails verification
      TestOutcome invalidLineLumped()
      {
        TestStatus success = true;

        static constexpr const char* CASE = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 1, "kv": 1.0}},
                    {"number": 2, "class": "Bus", "params": {"N": 1, "kv": 1.0}}],
          "devices": [{"class": "LineLumped", "id": "L1", "terminals": {"bus1": 1, "bus2": 2},
                       "params": {"N": 1, "K": 1, "conductors": [1], "dx": 2.0, "Zp": {"D": [[0.5]]}, "Yp": {"D": [[0.25]]}}}]
        })";

        const auto invalid = [](auto change)
        {
          auto line = nlohmann::json::parse(CASE);
          change(line["devices"][0]["params"]);
          return makeSystem(line.dump().c_str(), "{}") == nullptr;
        };

        success *= makeSystem(CASE, "{}") != nullptr;
        success *= invalid([](auto& params)
                           { params["conductors"] = {2}; });
        success *= invalid([](auto& params)
                           { params["conductors"] = {1, 1}; });
        success *= invalid([](auto& params)
                           { params["Zp"]["D"] = {{0.5, 0.0}, {0.0, 0.5}}; });
        success *= invalid([](auto& params)
                           { params["Yp"]["D"] = {{0.25, 0.0}, {0.0, 0.25}}; });

        return success.report(__func__);
      }

    private:
      /// Operator of gain 0.5 that reads the voltage of a single-phase bus and adds its output to the current balance
      static constexpr const char* ADMITTANCE_CASE = R"({
        "params": {"freq_base": 60.0, "va_base": 1.0e6},
        "buses": [{"number": 1, "class": "Bus", "params": {"N": 1, "kv": 1.0}}],
        "devices": [{"class": "VectorFit", "id": "Y1", "inputs": {"u": 1}, "outputs": {"y": 1}, "params": {"D": [[0.5]]}}]
      })";

      /// Load of impedance 2 + 8/(s + 4) on a single-phase bus of base voltage 1 kV, with a power base of 1 MVA
      static constexpr const char* LOAD_CASE = R"({
        "params": {"freq_base": 60.0, "va_base": 1.0e6},
        "buses": [{"number": 1, "class": "Bus", "params": {"N": 1, "kv": 1.0}}],
        "devices": [{"class": "LoadZ", "id": "LD1", "buses": {"bus": 1},
                     "params": {"N": 1, "Z": {"D": [[2.0]], "poles": [[-4.0, 0.0]], "residues": [[[[8.0, 0.0]]]]}}}]
      })";

      /// Frequency of 4 rad/s [Hz]
      static constexpr RealT FREQUENCY = FOUR<RealT> / (TWO<RealT> * std::numbers::pi_v<RealT>);

      static constexpr RealT ALPHA = 0.5;
      static constexpr RealT kTol  = 1.0e-11;

      /// System of the case at the state, or none if it cannot be allocated
      static std::unique_ptr<SystemT> makeSystem(const char* case_json, const char* state_json)
      {
        std::istringstream input(case_json);
        auto               system = std::make_unique<SystemT>(EMT::parseSystemModelData(input));
        if (system->allocate() != 0)
        {
          return nullptr;
        }
        EMT::applyState(nlohmann::json::parse(state_json), *system);
        if (system->initialize() != 0)
        {
          return nullptr;
        }
        return system;
      }

      /// Building the case at the state throws `std::invalid_argument`
      static bool rejected(const char* case_json, const char* state_json)
      {
        try
        {
          makeSystem(case_json, state_json);
        }
        catch (const std::invalid_argument&)
        {
          return true;
        }
        return false;
      }

      static bool rowsEqual(std::span<const RealT> rows, std::initializer_list<RealT> expected)
      {
        return std::ranges::equal(rows, expected, [](RealT row, RealT value)
                                  { return isEqual(row, value); });
      }
    };
  } // namespace Testing
} // namespace GridKit
