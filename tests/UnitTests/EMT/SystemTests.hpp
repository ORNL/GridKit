/**
 * @file SystemTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT system: case input, states, tolerances, tags, monitors and connections.
 */

#pragma once

#include <array>
#include <limits>
#include <map>
#include <span>
#include <sstream>
#include <stdexcept>
#include <string>
#include <variant>
#include <vector>

#include <nlohmann/json.hpp>

#include <GridKit/Model/EMT/ComponentLibrary.hpp>
#include <GridKit/Model/EMT/SystemModelImpl.hpp>
#include <GridKit/Model/VariableMonitorController.hpp>

#include "SystemCases.hpp"
#include "VariableCapacitor.hpp"

namespace GridKit
{
  namespace Testing
  {
    class SystemTests : private SystemCases
    {
      using LoadZT        = EMT::LoadZ<RealT, IdxT>;
      using CapacitorT    = EMT::VariableCapacitor<RealT, IdxT>;
      using ValueT        = EMT::InitialValue<RealT>;
      using DeviceT       = EMT::DeviceData<RealT, IdxT, CapacitorT::ModelDataT>;
      using InitialValues = EMT::VariableCapacitorInitialValues;
      using DataT         = EMT::SystemModelData<RealT, IdxT>;

      /// Buses of a case with variable capacitors, which the library does not have
      class CapacitorSystem : public SystemT
      {
      public:
        CapacitorSystem(const DataT& data, const std::vector<DeviceT>& capacitors)
          : SystemT(data)
        {
          for (const DeviceT& capacitor : capacitors)
          {
            capacitors_.push_back(&this->addDevice<CapacitorT>(capacitor, capacitor.model));
          }
          this->connectSignals();
        }

        CapacitorT& capacitor(size_t device)
        {
          return *capacitors_[device];
        }

        using SystemT::time;

      private:
        std::vector<CapacitorT*> capacitors_;
      };

      /// Two-phase bus at a constant voltage
      static DataT capacitorBus()
      {
        std::istringstream input(R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 2, "kv": 1.0}}],
          "devices": []
        })");
        auto               data = EMT::parseSystemModelData(input);
        std::istringstream state(R"({"buses": {"1": {"v": [1.0, 2.0]}}, "devices": {}})");
        EMT::applyState(state, data);
        return data;
      }

      /// Two-phase variable capacitor at bus 1 with signal ports `signals`, whose input is `u` and whose capacitance is `c`
      static DeviceT capacitorDevice(const char* id, const std::map<std::string, EMT::PortData<IdxT>>& signals, const ValueT& u, const ValueT& c)
      {
        DeviceT device;
        device.id                   = id;
        device.model.N              = 2;
        device.ports                = signals;
        device.ports["bus"]         = 1;
        device.model.initial_values = {{InitialValues::u, u}, {InitialValues::c, c}};
        return device;
      }

      static bool rejectsCapacitors(const std::vector<DeviceT>& capacitors)
      {
        return throws<std::invalid_argument>([&]
                                             { CapacitorSystem system(capacitorBus(), capacitors); });
      }

    public:
      /// Loads of impedance 0.25 s and 4/s on a single-phase bus, which resonate at 4 rad/s
      TestOutcome sinusoidalState()
      {
        TestStatus success = true;

        constexpr const char* CASE = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 1, "kv": 1.0}}],
          "devices": [{"class": "LoadZ", "id": "L1", "ports": {"bus": 1}, "params": {"N": 1, "Z": {"E": [[0.25]]}}},
                      {"class": "LoadZ", "id": "C1", "ports": {"bus": 1},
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

        // The value is the real part, and the derivative is minus the angular frequency times the imaginary part
        success *= rowsEqual(bus.y(EMT::BusInternalVariables::v), {1.0});
        success *= rowsEqual(bus.yp(EMT::BusInternalVariables::v), {4.0});
        success *= rowsEqual(inductance.y(EMT::LoadZInternalVariables::i), {1.0});
        success *= rowsEqual(inductance.yp(EMT::LoadZInternalVariables::i), {-4.0});
        success *= rowsEqual(capacitance.y(EMT::LoadZInternalVariables::z), {-0.25});
        success *= rowsEqual(capacitance.yp(EMT::LoadZInternalVariables::z), {-1.0});

        // The state is the steady state of the case
        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(bus.getResidual(EMT::BusInternalVariables::v), {0.0});
        success *= rowsEqual(inductance.getResidual(EMT::LoadZInternalVariables::i), {0.0});
        success *= rowsEqual(capacitance.getResidual(EMT::LoadZInternalVariables::i), {0.0});
        success *= rowsEqual(capacitance.getResidual(EMT::LoadZInternalVariables::z), {0.0});

        capacitance.y(EMT::LoadZInternalVariables::z)[0]  = 12.0;
        success                                          *= system->initialize() == 0;
        success                                          *= rowsEqual(capacitance.y(EMT::LoadZInternalVariables::z), {-0.25});

        auto invalid                      = state;
        invalid["devices"]["C1"]["z"]     = {{-0.25, 0.25}};
        success                          *= rejectedState(CASE, invalid);
        invalid                           = state;
        invalid["devices"]["C1"]["q"]     = {-0.25};
        success                          *= rejectedState(CASE, invalid);
        invalid                           = state;
        invalid["buses"]["1"]["v"][0]     = {1.0, -1.0, 0.0};
        success                          *= rejectedState(CASE, invalid);
        invalid                           = state;
        invalid["buses"]["1"]["v"][0][1]  = 1.0;
        success                          *= failsInitialization(CASE, invalid);
        state.erase("frequency");
        success *= rejectedState(CASE, state);
        for (const RealT frequency : {0.0, -FREQUENCY, std::numeric_limits<RealT>::infinity()})
        {
          state["frequency"]  = frequency;
          success            *= rejectedState(CASE, state);
        }

        return success.report(__func__);
      }

      /// A charged capacitor at DC has zero phase current and a nonzero current integral.
      TestOutcome capacitorCharge()
      {
        TestStatus            success  = true;
        constexpr const char* CASE     = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 1, "kv": 1.0}}],
          "devices": [{"class": "LoadZ", "id": "C1", "ports": {"bus": 1},
                       "params": {"N": 1, "Z": {"poles": [[0.0, 0.0]], "residues": [[[[4.0, 0.0]]]]}}}]
        })";
        auto                  state    = nlohmann::json::parse(R"({
          "buses": {"1": {"v": [1.0]}},
          "devices": {"C1": {"i": [0.0], "q": [-0.25]}}
        })");
        const auto            system   = makeSystem(CASE, state);
        success                       *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        auto& load  = system->device<LoadZT>("C1");
        auto  z     = load.y(EMT::LoadZInternalVariables::z);
        success    *= rowsEqual(z, {-0.25});
        success    *= rowsEqual(load.yp(EMT::LoadZInternalVariables::z), {0.0});

        // The load can initialize before the bus, independently of its live voltage.
        auto v   = system->bus("1").y(EMT::BusInternalVariables::v);
        v[0]     = 7.0;
        z[0]     = 2.0;
        success *= load.initialize() == 0;
        success *= rowsEqual(z, {-0.25}) && rowsEqual(v, {7.0});
        success *= system->initialize() == 0 && rowsEqual(v, {1.0});

        // The current is zero to the tolerance of the initial residual
        auto& capacitor     = state["devices"]["C1"];
        capacitor["i"]      = {1.0e-12};
        success            *= makeSystem(CASE, state) != nullptr;
        capacitor["i"]      = {1.0};
        success            *= failsInitialization(CASE, state);
        capacitor["i"]      = {0.0};
        capacitor["q"]      = {0.25};
        success            *= failsInitialization(CASE, state);
        capacitor["q"]      = {-0.25, 0.0};
        success            *= rejectedState(CASE, state);
        state["frequency"]  = FREQUENCY;
        capacitor["q"]      = {{-0.25, 0.0}};
        success            *= rejectedState(CASE, state);
        capacitor.erase("q");
        success *= rejectedState(CASE, state);
        return success.report(__func__);
      }

      /// Variables match a sinusoid to a tolerance relative to its phasor, also where the value or the derivative crosses zero.
      TestOutcome phasorTolerance()
      {
        TestStatus success = true;

        // The first current is at its peak and the second at a zero crossing
        const ValueT               current{.omega = 400.0, .values = {{2.0e4, 0.0}, {0.0, 2.0e4}}};
        const std::array<RealT, 2> y{2.0e4, 0.0};
        const std::array<RealT, 2> yp{0.0, -8.0e6};
        success *= current.matches(y, yp);

        const auto matches = [&](RealT error)
        {
          const std::array<RealT, 2> value{2.0e4, 2.0e4 * error};
          const std::array<RealT, 2> rate{8.0e6 * error, -8.0e6};
          return std::array{current.matches(value, yp), current.matches(y, rate)};
        };
        success *= matches(1.0e-10) == std::array{true, true};
        success *= matches(1.0e-8) == std::array{false, false};

        // A constant has no derivative
        const ValueT constant{.values = {2.0e4, 0.0}};
        success *= constant.matches(y, std::array<RealT, 2>{0.0, 0.0});
        success *= !constant.matches(y, yp);

        // Only an instantaneous real output may take its derivative from the model.
        using EMT::InitialDerivative;
        success *= constant.matches(y, yp, InitialDerivative::model);
        success *= !constant.matches(yp, y, InitialDerivative::model);
        success *= !constant.matches(y, std::array<RealT, 2>{0.0, std::numeric_limits<RealT>::infinity()}, InitialDerivative::model);
        success *= !current.matches(y, std::array<RealT, 2>{0.0, 0.0}, InitialDerivative::model);

        return success.report(__func__);
      }

      /// All case entries and all required initial values must be present, including zeros.
      TestOutcome initialValues()
      {
        TestStatus success = true;

        const auto system  = makeSystem(LOAD_CASE);
        success           *= system && system->initialize() != 0;

        const auto state  = nlohmann::json::parse(R"({"buses": {"1": {"v": [0.0]}}, "devices": {"LD1": {"i": [0.0]}}})");
        success          *= makeSystem(LOAD_CASE, state) != nullptr;

        auto invalid = state;
        invalid["devices"]["LD1"].erase("i");
        success                        *= rejectedState(LOAD_CASE, invalid);
        invalid                         = state;
        invalid["devices"]["LD1"]["z"]  = {0.0};
        success                        *= rejectedState(LOAD_CASE, invalid);
        invalid                         = state;
        invalid["devices"]["LD1"]["q"]  = {0.0};
        success                        *= rejectedState(LOAD_CASE, invalid);
        invalid                         = state;
        invalid["devices"]["LD2"]       = invalid["devices"]["LD1"];
        success                        *= rejectedState(LOAD_CASE, invalid);
        invalid["devices"].erase("LD1");
        success *= rejectedState(LOAD_CASE, invalid);
        invalid  = state;
        invalid["buses"]["1"].erase("v");
        success                        *= rejectedState(LOAD_CASE, invalid);
        invalid                         = state;
        invalid["devices"]["LD1"]["i"]  = {std::numeric_limits<RealT>::quiet_NaN()};
        success                        *= rejectedState(LOAD_CASE, invalid);
        invalid["devices"]["LD1"]["i"]  = {false};
        success                        *= rejectedState(LOAD_CASE, invalid);

        invalid                         = state;
        invalid["buses"]["1"]["v"]      = {0.0, 0.0};
        success                        *= rejectedState(LOAD_CASE, invalid);
        invalid                         = state;
        invalid["devices"]["LD1"]["i"]  = {0.0, 0.0};
        success                        *= rejectedState(LOAD_CASE, invalid);

        return success.report(__func__);
      }

      /// A rejected state leaves the previous operating point intact.
      TestOutcome replaceState()
      {
        TestStatus         success = true;
        std::istringstream input(LOAD_CASE);
        auto               data = EMT::parseSystemModelData(input);

        const auto state = nlohmann::json::parse(R"({"buses": {"1": {"v": [0.0]}}, "devices": {"LD1": {"i": [0.0]}}})");

        auto invalid               = state;
        invalid["buses"]["1"]["v"] = {2.0};
        invalid["devices"]["LD1"].erase("i");
        success *= throws<std::invalid_argument>([&]
                                                 { EMT::applyState(invalid, data); });
        success *= !data.has_state && std::get<EMT::BusData<RealT, IdxT>>(data.buses.front().model).initial_values.empty();
        EMT::applyState(state, data);
        invalid["devices"]["LD1"]  = {{"i", {0.0}}, {"q", {1.0}}};
        success                   *= throws<std::invalid_argument>([&]
                                                 { EMT::applyState(invalid, data); });
        SystemT system(data);
        success *= data.has_state && system.allocate() == 0 && system.initialize() == 0;

        return success.report(__func__);
      }

      /// The currents of the devices at a bus sum to zero in each phase, for all time.
      TestOutcome currentBalance()
      {
        TestStatus success = true;

        // Loads of opposite impedance with coupled phases
        constexpr const char* CASE = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 2, "kv": 1.0}}],
          "devices": [{"class": "LoadZ", "id": "LD1", "ports": {"bus": 1}, "params": {"N": 2, "Z": {"D": [[2.0, 1.0], [0.0, 2.0]]}}},
                      {"class": "LoadZ", "id": "LD2", "ports": {"bus": 1}, "params": {"N": 2, "Z": {"D": [[-2.0, -1.0], [0.0, -2.0]]}}}]
        })";

        const auto state  = nlohmann::json::parse(R"({
          "frequency": 60.0,
          "buses": {"1": {"v": [[0.0, -4.0], [0.0, -4.0]]}},
          "devices": {"LD1": {"i": [[0.0, 1.0], [0.0, 2.0]]}, "LD2": {"i": [[0.0, -1.0], [0.0, -2.0]]}}
        })");
        success          *= makeSystem(CASE, state) != nullptr;

        // The current is zero at the initial time but has no return path.
        auto unbalanced          = nlohmann::json::parse(R"({
          "frequency": 60.0,
          "buses": {"1": {"v": [[-1.0, -3.0]]}},
          "devices": {"LD1": {"i": [[0.0, 1.0]]}}
        })");
        unbalanced["frequency"]  = FREQUENCY;
        success                 *= failsInitialization(LOAD_CASE, unbalanced);

        // The voltage and the current agree at the initial time but have different frequencies.
        unbalanced["buses"]["1"]["v"]      = {{0.0, 1.0}};
        unbalanced["devices"]["LD1"]["i"]  = {0.0};
        success                           *= failsInitialization(LOAD_CASE, unbalanced);

        // Each imaginary current is below the absolute tolerance. Their sum exceeds it.
        auto parallel  = nlohmann::json::parse(R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 1, "kv": 1.0}}],
          "devices": [{"class": "LoadZ", "id": "LD1", "ports": {"bus": 1}, "params": {"N": 1, "Z": {"D": [[2.0]]}}}]
        })");
        auto small     = nlohmann::json::parse(R"({
          "frequency": 60.0,
          "buses": {"1": {"v": [[0.0, -1.5e-9]]}},
          "devices": {"LD1": {"i": [[0.0, 0.75e-9]]}}
        })");
        success       *= makeSystem(parallel.dump().c_str(), small) != nullptr;
        parallel["devices"].push_back(parallel["devices"][0]);
        parallel["devices"][1]["id"]  = "LD2";
        small["devices"]["LD2"]       = small["devices"]["LD1"];
        success                      *= failsInitialization(parallel.dump().c_str(), small);

        return success.report(__func__);
      }

      /// Roundoff in the pole equation scales with the input in SI units.
      TestOutcome poleResidual()
      {
        TestStatus success = true;

        constexpr const char* CASE = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 1, "kv": 1.0}}],
          "devices": [{"class": "LoadZ", "id": "LD1", "ports": {"bus": 1},
                       "params": {"N": 1, "Z": {"poles": [[-7.0, 0.0]], "residues": [[[[7.0, 0.0]]]]}}},
                      {"class": "LoadZ", "id": "LD2", "ports": {"bus": 1}, "params": {"N": 1, "Z": {"D": [[-1.0]]}}}]
        })";

        const auto state  = nlohmann::json::parse(R"({
          "buses": {"1": {"v": [-1000000000.01]}},
          "devices": {"LD1": {"i": [1000000000.01]}, "LD2": {"i": [-1000000000.01]}}
        })");
        success          *= makeSystem(CASE, state) != nullptr;

        return success.report(__func__);
      }

      /// A constant current sets the memory states of a conjugate pair, whose derivatives are zero.
      TestOutcome constantState()
      {
        TestStatus success = true;

        constexpr const char* CASE = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 1, "kv": 1.0}}],
          "devices": [{"class": "LoadZ", "id": "LD1", "ports": {"bus": 1},
                       "params": {"N": 1, "Z": {"D": [[1.0]], "poles": [[-1.0, 2.0], [-1.0, -2.0]],
                                                "residues": [[[[1.0, 0.5], [1.0, -0.5]]]]}}},
                      {"class": "LoadZ", "id": "LD2", "ports": {"bus": 1}, "params": {"N": 1, "Z": {"D": [[-1.0]]}}}]
        })";

        const auto state = nlohmann::json::parse(R"({
          "buses": {"1": {"v": [-0.5]}},
          "devices": {"LD1": {"i": [0.5]}, "LD2": {"i": [-0.5]}}
        })");

        const auto system  = makeSystem(CASE, state);
        success           *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }
        auto& load  = system->device<LoadZT>("LD1");
        success    *= rowsEqual(load.y(EMT::LoadZInternalVariables::z), {0.1, 0.2});
        success    *= rowsEqual(load.yp(EMT::LoadZInternalVariables::z), {0.0, 0.0});

        return success.report(__func__);
      }

      /// Reject invalid system bases, indices, model entries and connections
      TestOutcome invalidInput()
      {
        TestStatus success = true;

        constexpr const char* UNKNOWN_PARAMETER = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 1, "kv": 1.0}}],
          "devices": [{"class": "LoadZ", "id": "LD1", "ports": {"bus": 1}, "params": {"N": 1, "R": 1.0}}]
        })";

        constexpr const char* UNKNOWN_PORT = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 1, "kv": 1.0}}],
          "devices": [{"class": "LoadZ", "id": "LD1", "ports": {"bus": 1, "bus2": 1}, "params": {"N": 1}}]
        })";

        constexpr const char* MISSING_BUS = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 1, "kv": 1.0}}],
          "devices": [{"class": "LoadZ", "id": "LD1", "ports": {}, "params": {"N": 1}}]
        })";

        constexpr const char* UNKNOWN_MONITOR = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 1, "kv": 1.0}}],
          "devices": [{"class": "LoadZ", "id": "LD1", "ports": {"bus": 1}, "params": {"N": 1}, "mon": ["v"]}]
        })";

        success *= rejected(UNKNOWN_PARAMETER);
        success *= rejected(UNKNOWN_PORT);
        success *= rejected(MISSING_BUS);
        success *= rejected(UNKNOWN_MONITOR);

        // Whether the load case is rejected with `value` at `path`
        const auto rejects = [](const char* path, const nlohmann::json& value)
        {
          auto invalid                                = nlohmann::json::parse(LOAD_CASE);
          invalid[nlohmann::json::json_pointer{path}] = value;
          return rejected(invalid.dump().c_str());
        };
        success *= rejects("/buses/0/number", 1.9);
        success *= rejects("/devices/0/params/N", 1.9);
        success *= rejects("/devices/0/ports/bus", 1.9);
        success *= rejects("/devices/0/ports/bus", "1");

        // A bus port names a bus of the case with as many phases, and a bus entry is a bus
        success *= rejects("/devices/0/ports/bus", 2);
        success *= rejects("/devices/0/params/N", 2);
        success *= rejects("/buses/0/class", "LoadZ");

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

        // The load can set its tolerances before the bus.
        system->bus("1").absoluteTolerance(EMT::BusInternalVariables::v)[0]  = 7.0;
        success                                                             *= load.setAbsoluteTolerance(REL_TOL) == 0;
        success                                                             *= rowsEqual(load.absoluteTolerance(EMT::LoadZInternalVariables::i), {1.0});
        success                                                             *= rowsEqual(load.absoluteTolerance(EMT::LoadZInternalVariables::z), {0.25});

        success *= system->setAbsoluteTolerance(REL_TOL) == 0;
        success *= rowsEqual(system->bus("1").absoluteTolerance(EMT::BusInternalVariables::v), {1.0});
        success *= rowsEqual(load.absoluteTolerance(EMT::LoadZInternalVariables::i), {1.0});
        success *= rowsEqual(load.absoluteTolerance(EMT::LoadZInternalVariables::z), {0.25});

        return success.report(__func__);
      }

      /// A variable is differential when the residual of any model depends on its derivative
      TestOutcome differentialVariables()
      {
        TestStatus success = true;

        const auto load  = makeSystem(LOAD_CASE);
        success         *= load && load->tagDifferentiable() == 0;
        success         *= load && load->tag() == std::vector<bool>{false, false, true};

        // The voltage of the second phase depends on the derivative of the first current only.
        constexpr const char* INDUCTANCE  = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 2, "kv": 1.0}}],
          "devices": [{"class": "LoadZ", "id": "LD1", "ports": {"bus": 1}, "params": {"N": 2, "Z": {"E": [[0.0, 0.0], [0.25, 0.0]]}}}]
        })";
        const auto            inductance  = makeSystem(INDUCTANCE);
        success                          *= inductance && inductance->tagDifferentiable() == 0;
        success                          *= inductance && inductance->tag() == std::vector<bool>{false, false, true, false};

        // A capacitor uses the derivative of the bus voltage.
        const ValueT    zero{.values = {0.0, 0.0}};
        CapacitorSystem capacitor(capacitorBus(), {capacitorDevice("C1", {}, zero, zero)});
        success *= capacitor.allocate() == 0 && capacitor.tagDifferentiable() == 0;
        success *= capacitor.tag() == std::vector<bool>{true, true, false, false, true, true};

        return success.report(__func__);
      }

      /// A monitor is a monitorable variable of a bus or a device
      TestOutcome monitors()
      {
        TestStatus success = true;

        auto monitored                  = nlohmann::json::parse(LOAD_CASE);
        monitored["buses"][0]["mon"]    = {"v"};
        monitored["devices"][0]["mon"]  = {"i"};
        const auto system               = makeSystem(monitored.dump().c_str());
        success                        *= system && system->monitoring();

        // The bus voltage, the memory states and their members are not monitors of the load
        for (const auto* name : {"v", "z", "z.w"})
        {
          monitored["devices"][0]["mon"]  = {name};
          success                        *= rejected(monitored.dump().c_str());
        }

        return success.report(__func__);
      }

      /// A monitor is an internal variable, or computed from the internal and external ones without adding a variable
      TestOutcome computedMonitor()
      {
        TestStatus success = true;

        const ValueT    u{.values = {0.5, 1.5}};
        const ValueT    c{.values = {0.25, 2.25}};
        CapacitorSystem system(capacitorBus(), {capacitorDevice("C1", {}, u, c)});
        success *= system.allocate() == 0 && system.initialize() == 0;
        success *= system.size() == 6;
        if (!success)
        {
          return success.report(__func__);
        }

        EMT::Monitor<RealT, IdxT> monitored;
        monitored.add(system.capacitor(0), EMT::VariableCapacitorMonitorableVariables::c);
        monitored.add(system.capacitor(0), EMT::VariableCapacitorMonitorableVariables::i);

        const RealT                             time{0.5};
        std::ostringstream                      output;
        Model::VariableMonitorController<RealT> monitor(time);
        monitor.addMonitor(&monitored);
        monitor.addSink({Model::VariableMonitorFormat::CSV}, output);
        monitor.start();

        // The current is minus the capacitance times the derivative of the bus voltage at the time of the output
        std::ranges::copy(std::vector<RealT>{2.0, -4.0}, system.bus("1").yp(EMT::BusInternalVariables::v).begin());
        monitor.print();

        std::istringstream lines(output.str());
        std::string        line;
        std::getline(lines, line);
        success *= line == "t,VariableCapacitor_C1_c[1],VariableCapacitor_C1_c[2],VariableCapacitor_C1_i[1],VariableCapacitor_C1_i[2]";
        std::vector<RealT> row;
        while (std::getline(lines, line, ','))
        {
          row.push_back(std::stod(line));
        }
        success *= rowsEqual(row, {0.5, 0.25, 2.25, -0.5, 9.0});

        return success.report(__func__);
      }

      /// Devices at a bus and at single phases of it
      TestOutcome busPhases()
      {
        TestStatus success = true;

        constexpr const char* CASE    = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 3, "kv": 1.0}}],
          "devices": [{"class": "LoadZ", "id": "G1", "ports": {"bus": 1},
                       "params": {"N": 3, "Z": {"D": [[-1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, -1.0]]}}},
                      {"class": "LoadZ", "id": "LA", "ports": {"bus": [1, 1]}, "params": {"N": 1, "Z": {"D": [[1.0]]}}},
                      {"class": "LoadZ", "id": "LB", "ports": {"bus": [1, 2]}, "params": {"N": 1, "Z": {"D": [[1.0]]}}},
                      {"class": "LoadZ", "id": "LC", "ports": {"bus": [1, 3]}, "params": {"N": 1, "Z": {"D": [[1.0]]}}}]
        })";
        const auto            state   = nlohmann::json::parse(R"({
          "frequency": 60.0,
          "buses": {"1": {"v": [[0.0, 1.0], [0.0, 2.0], [0.0, 3.0]]}},
          "devices": {"G1": {"i": [[0.0, 1.0], [0.0, 2.0], [0.0, 3.0]]},
                      "LA": {"i": [[0.0, -1.0]]}, "LB": {"i": [[0.0, -2.0]]}, "LC": {"i": [[0.0, -3.0]]}}
        })");
        const auto            system  = makeSystem(CASE, state);
        success                      *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        auto& bus                                  = system->bus("1");
        auto& load                                 = system->device<LoadZT>("LC");
        success                                   *= system->size() == 9;
        bus.y(EMT::BusInternalVariables::v)[2]     = 0.25;
        load.y(EMT::LoadZInternalVariables::i)[0]  = -0.5;
        success                                   *= system->evaluateResidual() == 0;
        success                                   *= rowsEqual(load.getResidual(EMT::LoadZInternalVariables::i), {-0.25});
        success                                   *= rowsEqual(bus.getResidual(EMT::BusInternalVariables::v), {0.0, 0.0, -0.5});
        success                                   *= rowsEqual(system->bus("1.3").y(EMT::BusInternalVariables::v), {0.25});
        success                                   *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, kTol);

        // A current that disagrees with the voltage of its phase
        auto wrong                   = state;
        wrong["devices"]["LB"]["i"]  = {{0.0, -3.0}};
        success                     *= makeSystem(CASE, wrong) == nullptr;

        for (const auto& port : {R"([1, 4])", R"([1, 0])", R"([2, 1])", R"([1])", R"([1, 3, 1])", R"([1, 1.5])", R"(1)"})
        {
          auto invalid                           = nlohmann::json::parse(CASE);
          invalid["devices"][1]["ports"]["bus"]  = nlohmann::json::parse(port);
          success                               *= rejected(invalid.dump().c_str());
        }
        auto signal                         = nlohmann::json::parse(CASE);
        signal["devices"][1]["ports"]["i"]  = {8, 1};
        success                            *= rejected(signal.dump().c_str());

        // Only the voltage of the connected phase is differential, and the monitor reads its derivative
        std::istringstream input(R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 2, "kv": 1.0}}],
          "devices": []
        })");
        auto               data = EMT::parseSystemModelData(input);
        std::istringstream values(R"({"buses": {"1": {"v": [1.0, 2.0]}}, "devices": {}})");
        EMT::applyState(values, data);
        auto device               = capacitorDevice("C1", {}, ValueT{.values = {1.5}}, ValueT{.values = {2.25}});
        device.model.N            = 1;
        device.ports["bus"].phase = 2;
        CapacitorSystem capacitor(data, {device});
        success *= capacitor.allocate() == 0 && capacitor.initialize() == 0 && capacitor.tagDifferentiable() == 0;
        success *= capacitor.tag() == std::vector<bool>{false, true, false, true};
        std::ranges::copy(std::vector<RealT>{2.0, -4.0}, capacitor.bus("1").yp(EMT::BusInternalVariables::v).begin());
        success *= capacitor.capacitor(0).monitored(EMT::VariableCapacitorMonitorableVariables::i).value(0) == 9.0;

        return success.report(__func__);
      }

      /// A signal input that the case leaves out is a system input, which the state gives and which is not a variable
      TestOutcome openInput()
      {
        TestStatus success = true;

        const ValueT u{.values = {0.5, 1.5}};
        const ValueT c{.values = {0.25, 2.25}};

        CapacitorSystem system(capacitorBus(), {capacitorDevice("C1", {}, u, c)});
        success *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }

        // The bus voltage, capacitance and filtered command of two phases
        auto&      capacitor  = system.capacitor(0);
        const auto input      = system.input(capacitor, EMT::VariableCapacitorSignalInputs::u);
        success              *= system.size() == 6;
        success              *= rowsEqual(input, {0.5, 1.5});

        // A new input changes the residual, and it adds no column to the Jacobian
        input[0] = 2.0;
        std::ranges::copy(std::vector<RealT>{0.5, -0.25}, system.bus("1").yp(EMT::BusInternalVariables::v).begin());
        success *= system.evaluateResidual() == 0;
        success *= rowsEqual(capacitor.getResidual(EMT::VariableCapacitorInternalVariables::w), {1.5, 0.0});
        success *= rowsEqual(system.bus("1").getResidual(EMT::BusInternalVariables::v), {-0.125, 0.5625});
        success *= jacobianMatchesResidual(system, ZERO<RealT>, ALPHA, kTol);

        // The state gives an open input one constant per entry
        CapacitorSystem invalid(capacitorBus(), {capacitorDevice("C1", {}, {.omega = 1.0, .values = {0.5, 1.5}}, c)});
        success *= invalid.allocate() == 0 && invalid.initialize() != 0;
        success *= rejectsCapacitors({capacitorDevice("C1", {}, {.values = {0.5}}, c)});

        // The output is required even when it has no signal number or readers.
        auto missing = capacitorDevice("C1", {}, u, c);
        missing.model.initial_values.erase(InitialValues::c);
        success *= rejectsCapacitors({missing});

        return success.report(__func__);
      }

      /// A signal input reads the output of a device that the case lists after it, in place
      TestOutcome signals()
      {
        TestStatus success = true;

        constexpr IdxT SIGNAL = 7;

        // C2 squares its input, and C1 squares the capacitance of C2
        const auto reader = capacitorDevice("C1", {{"u", SIGNAL}}, {.values = {0.25, 2.25}}, {.values = {0.0625, 5.0625}});
        const auto source = capacitorDevice("C2", {{"c", SIGNAL}}, {.values = {0.5, 1.5}}, {.values = {0.25, 2.25}});

        CapacitorSystem system(capacitorBus(), {reader, source});
        success *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }

        // The signal adds no variable to the bus and the two capacitors
        success *= system.size() == 10;
        success *= throws<std::invalid_argument>([&]
                                                 { system.input(system.capacitor(0), EMT::VariableCapacitorSignalInputs::u); });

        system.capacitor(1).y(EMT::VariableCapacitorInternalVariables::c)[0]  = 0.5;
        success                                                              *= system.evaluateResidual() == 0;
        success                                                              *= rowsEqual(system.capacitor(0).getResidual(EMT::VariableCapacitorInternalVariables::w), {0.25, 0.0});
        success                                                              *= rowsEqual(system.capacitor(1).getResidual(EMT::VariableCapacitorInternalVariables::c), {-0.25, 0.0});
        success                                                              *= jacobianMatchesResidual(system, ZERO<RealT>, ALPHA, kTol);

        // The state gives both ends of a signal the same value
        auto inconsistent                                   = reader;
        inconsistent.model.initial_values[InitialValues::u] = {.values = {0.25, 2.0}};
        CapacitorSystem disagreeing(capacitorBus(), {inconsistent, source});
        success *= disagreeing.allocate() == 0 && disagreeing.initialize() != 0;

        // The same real parts satisfy the instantaneous residual, even for different waveforms.
        auto sinusoid                                   = source;
        sinusoid.model.initial_values[InitialValues::c] = {.omega = 1.0, .values = {0.25, 2.25}};
        CapacitorSystem frequency(capacitorBus(), {reader, sinusoid});
        success *= frequency.allocate() == 0 && frequency.initialize() != 0;

        // With u = (1 + j) w the filter gives the same real w at omega = 1.
        inconsistent.model.initial_values[InitialValues::u] = {.omega = 1.0, .values = {{0.25, 0.25}, {2.25, 2.25}}};
        CapacitorSystem quadrature(capacitorBus(), {inconsistent, sinusoid});
        success *= quadrature.allocate() == 0 && quadrature.initialize() != 0;

        // A signal has one source, of the size that its readers expect
        auto second  = source;
        second.id    = "C3";
        success     *= rejectsCapacitors({reader});
        success     *= rejectsCapacitors({reader, source, second});

        auto data = capacitorBus();
        data.buses.push_back(data.buses.front());
        data.buses.back().id = "2";
        auto& bus            = std::get<EMT::BusData<RealT, IdxT>>(data.buses.back().model);
        bus.N                = 1;
        bus.initial_values[EMT::BusInitialValues::v].values.resize(1);
        auto narrow                  = reader;
        narrow.model.N               = 1;
        narrow.ports["bus"]          = 2;
        narrow.model.initial_values  = {{InitialValues::u, {.values = {0.25}}}, {InitialValues::c, {.values = {0.0625}}}};
        success                     *= throws<std::invalid_argument>([&]
                                                 { CapacitorSystem narrowed(data, {narrow, source}); });

        return success.report(__func__);
      }

      /// The current signal of a load shares the variable of the bus current balance.
      TestOutcome currentSignal()
      {
        TestStatus success = true;
        using Variables    = EMT::VariableCapacitorInternalVariables;

        std::istringstream input(R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 2, "kv": 1.0}}],
          "devices": [{"id": "L1", "class": "LoadZ", "ports": {"bus": 1, "i": 8},
                       "params": {"N": 2, "Z": {"D": [[-2.0, 0.0], [0.0, -2.0]]}}},
                      {"id": "L2", "class": "LoadZ", "ports": {"bus": 1},
                       "params": {"N": 2, "Z": {"D": [[2.0, 0.0], [0.0, 2.0]]}}}]
        })");
        auto               data  = EMT::parseSystemModelData(input);
        auto               state = nlohmann::json::parse(R"({
          "buses": {"1": {"v": [[2.0, 0.0], [4.0, 0.0]]}},
          "devices": {"L1": {"i": [[1.0, 0.0], [2.0, 0.0]]}, "L2": {"i": [[-1.0, 0.0], [-2.0, 0.0]]}}
        })");
        state["frequency"]       = FREQUENCY / FOUR<RealT>;
        EMT::applyState(state, data);

        // At 1 rad/s, w = u / (1 + j) and dc/dt = 2 w dw/dt.
        auto            reader = capacitorDevice("C1", {{"u", 8}}, {.omega = 1.0, .values = {1.0, 2.0}}, {.values = {0.25, 1.0}});
        CapacitorSystem system(data, {reader});
        success *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        success                                                          *= system.size() == 10;
        success                                                          *= rowsEqual(system.capacitor(0).yp(Variables::c), {0.5, 2.0});
        system.device<LoadZT>("L1").y(EMT::LoadZInternalVariables::i)[1]  = 4.0;
        success                                                          *= system.evaluateResidual() == 0;
        success                                                          *= rowsEqual(system.capacitor(0).getResidual(Variables::w), {0.0, 2.0});

        // A phasor with the same value but a prescribed zero rate must fail.
        reader.model.initial_values.at(InitialValues::c).omega = 1.0;
        CapacitorSystem invalid(data, {reader});
        success *= invalid.allocate() == 0 && invalid.initialize() != 0;

        // A signal has one source, and a bus has no signal ports.
        auto duplicate                       = data;
        duplicate.devices.back().ports["i"]  = 8;
        success                             *= throws<std::invalid_argument>([&]
                                                 { SystemT system(duplicate); });
        data.buses.front().ports["v"]        = 7;
        success                             *= throws<std::invalid_argument>([&]
                                                 { SystemT system(data); });
        return success.report(__func__);
      }

      /// Each device initializes its memory from its own input, even in a feedback loop.
      TestOutcome initializationOrder()
      {
        TestStatus success = true;
        using Variables    = EMT::VariableCapacitorInternalVariables;

        const auto state = nlohmann::json::parse(R"({
          "C1": {"u": [0.25, 2.25], "c": [0.0625, 5.0625]},
          "C2": {"u": [0.5, 1.5], "c": [0.25, 2.25]}
        })");
        DeviceT    reader{.id = "C1", .model = {.N = 2}, .ports = {{"bus", 1}, {"u", 7}}};
        DeviceT    source{.id = "C2", .model = {.N = 2}, .ports = {{"bus", 1}, {"c", 7}}};
        reader.model.initial_values = EMT::readInitialValues(state.at("C1"), 0.0, reader.id, reader.model);
        source.model.initial_values = EMT::readInitialValues(state.at("C2"), 0.0, source.id, source.model);
        for (const size_t first : {0u, 1u})
        {
          CapacitorSystem system(capacitorBus(), first == 0 ? std::vector{reader, source} : std::vector{source, reader});
          success *= system.allocate() == 0 && system.initialize() == 0;
          if (!success)
          {
            return success.report(__func__);
          }
          auto& load    = system.capacitor(first);
          auto& supply  = system.capacitor(1 - first);
          success      *= rowsEqual(load.y(Variables::w), {0.25, 2.25});

          // Reinitialize the reader alone with stale values at its source.
          supply.y(Variables::c)[0]  = 3.0;
          load.y(Variables::w)[0]    = 4.0;
          load.yp(Variables::w)[1]   = 5.0;
          success                   *= load.initialize() == 0;
          success                   *= rowsEqual(load.y(Variables::w), {0.25, 2.25});
          success                   *= rowsEqual(load.yp(Variables::w), {0.0, 0.0});
          success                   *= rowsEqual(supply.y(Variables::c), {3.0, 2.25});
          auto input                 = system.input(supply, EMT::VariableCapacitorSignalInputs::u);
          input[0]                   = 4.0;
          system.updateTime(0.5, ALPHA);
          success *= system.time() == 0.5;
          success *= system.initialize() == 0;
          success *= system.time() == 0.0;
          success *= rowsEqual(input, {0.5, 1.5});
          success *= rowsEqual(supply.y(Variables::c), {0.25, 2.25});
        }

        const ValueT    value{.values = {1.0, 0.0}};
        const auto      a = capacitorDevice("A", {{"u", 7}, {"c", 8}}, value, value);
        const auto      b = capacitorDevice("B", {{"u", 8}, {"c", 7}}, value, value);
        CapacitorSystem loop(capacitorBus(), {a, b});
        success *= loop.allocate() == 0 && loop.initialize() == 0;
        for (const auto port : {InitialValues::u, InitialValues::c})
        {
          auto incomplete = a;
          incomplete.model.initial_values.erase(port);
          success *= rejectsCapacitors({incomplete, b});
        }
        return success.report(__func__);
      }

      /// A layout is set once, and `visit` requires a library model
      TestOutcome layout()
      {
        TestStatus success = true;

        struct Probe final : EMT::Component<RealT, IdxT>
        {
          int initialize() override
          {
            return 0;
          }

          Model::ConfigurationChecks verify() const override
          {
            return Model::ConfigurationChecks("Probe");
          }

          void setLayoutTwice()
          {
            this->setLayout({1}, {}, {});
            this->setLayout({1}, {}, {});
          }
        };

        success *= throws<std::logic_error>([]
                                            { Probe{}.setLayoutTwice(); });
        success *= throws<std::logic_error>([]
                                            {
                                              Probe probe;
                                              EMT::ComponentLibrary<RealT, IdxT>::visit(probe, [](auto&) {}); });

        return success.report(__func__);
      }
    };
  } // namespace Testing
} // namespace GridKit
