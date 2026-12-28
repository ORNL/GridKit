/**
 * @file EMTIntegrationTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Integration of EMT cases from a state.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <nlohmann/json.hpp>

#include <GridKit/Model/EMT/SystemModel.hpp>
#include <GridKit/Model/EMT/SystemModelData.hpp>
#include <GridKit/Solver/Dynamic/Ida.hpp>
#include <GridKit/Testing/Testing.hpp>

namespace GridKit
{
  namespace Testing
  {
    class EMTIntegrationTests
    {
      using SystemT = EMT::SystemModel<double, size_t>;
      using IdaT    = AnalysisManager::Sundials::Ida<double, size_t>;
      using json    = nlohmann::json;

    public:
      /**
       * A source of peak voltage 2 at 4 rad/s behind conductance 1 and a load
       * of impedance 4/s are at bus 1, and loads of impedance 1 and 0.25 s at
       * bus 2. Told to open, the switch between the buses opens at the next
       * zero of its current. Nothing jumps there: the voltage of bus 1 goes on
       * to that of the source and its load alone, and the current that the
       * loads at bus 2 exchange decays. Told to close, the switch does so at
       * once, and the voltage of bus 2 jumps to that of bus 1.
       */
      TestOutcome switchOpensAndCloses()
      {
        TestStatus success = true;

        SystemT system(makeSystemData(CASE, STATE));
        success *= system.allocate() == 0;

        const auto matches = [&system](double v1, double v2, double i12, double i)
        {
          return isEqual(system.getBus(1)->y().getData()[0], v1, TOLERANCE)
                 && isEqual(system.getBus(2)->y().getData()[0], v2, TOLERANCE)
                 && isEqual(system.getComponent("Switch_S1")->y().getData()[0], i12, TOLERANCE)
                 && isEqual(system.getComponent("LoadZ_L2")->y().getData()[0], -i, TOLERANCE);
        };

        // The state is consistent, so the integration starts from it as given.
        IdaT ida(&system);
        ida.setTolerance(1.0e-8);
        ida.setSuppressAlgebraicErrors(true);
        success *= ida.configureSimulation() == 0;
        success *= ida.initializeSimulation(0.0, false) == 0;

        // The current of the switch is cos(4 t) + sin(4 t), and that of the inductance is sin(4 t).
        ida.setStopTime(T_COMMAND);
        ida.runSimulation(T_COMMAND);
        success *= !system.set("Switch_S1", "open", {1.0});
        success *= ida.restartSimulation(false) == 0;
        ida.setStopTime(T_CLOSE);
        ida.runSimulation(T_CLOSE);

        double i  = 0.5 * std::numbers::sqrt2 * std::exp(-4.0 * (T_CLOSE - T_ZERO));
        double v  = std::numbers::sqrt2 * std::cos(4.0 * T_CLOSE - 0.25 * std::numbers::pi) - i;
        success  *= matches(v, -i, 0.0, i);

        success *= system.set("Switch_S1", "open", {0.0});
        success *= ida.restartSimulation(true) == 0;
        ida.runSimulation(T_FINAL);

        // The deviations from cos(4 t) and sin(4 t) decay with the double eigenvalue -4.
        const double tau  = 4.0 * (T_FINAL - T_CLOSE);
        const double dv   = v - std::cos(4.0 * T_CLOSE);
        const double di   = i - std::sin(4.0 * T_CLOSE);
        v                 = std::cos(4.0 * T_FINAL) + std::exp(-tau) * (dv - tau * (dv + di));
        i                 = std::sin(4.0 * T_FINAL) + std::exp(-tau) * (di + tau * (dv + di));
        success          *= matches(v, v, v + i, i);

        return success.report(__func__);
      }

      /**
       * A matched source of 2 V feeds a line and a load of three times its
       * characteristic impedance, which returns half of the wave. A quarter of
       * each wave travels for 0.05 s, the rest for 0.1 s, and the reflected
       * wave travels both ways again.
       */
      TestOutcome lineReflections()
      {
        TestStatus success = true;

        std::vector<long> steps;
        for (const double dt : {0.0, 0.007, 0.037})
        {
          SystemT system(makeSystemData(LINE_CASE, LINE_STATE));
          success *= system.allocate() == 0;

          IdaT ida(&system);
          ida.setTolerance(1.0e-7);
          if (dt == 0.0)
          {
            ida.setMaxSteps(0); // Request the default limit explicitly.
          }
          success *= closeSwitch(system, ida, dt);
          success *= isEqual(system.nextArrival(), 1.05);

          const auto check = [&](double t)
          {
            const auto after = [t](double arrival)
            {
              return static_cast<double>(t > arrival);
            };
            const double v3  = 1.5 * (0.25 * after(1.05) + 0.75 * after(1.1));
            const double v2  = 1.0 + 0.5 * (0.25 * 0.25 * after(1.1) + 2.0 * 0.25 * 0.75 * after(1.15) + 0.75 * 0.75 * after(1.2));
            success         *= isEqual(system.getBus(2)->y().getData()[0], v2, TOLERANCE);
            success         *= isEqual(system.getBus(3)->y().getData()[0], v3, TOLERANCE);
          };
          ida.runSimulation(1.4, dt, check);
          steps.push_back(ida.getStats().num_steps_);
        }

        // The outputs do not change the steps.
        success *= steps[1] == steps[0] && steps[2] == steps[0];

        return success.report(__func__);
      }

      /// A pulse that ends long before it arrives keeps its shape.
      TestOutcome linePulse()
      {
        TestStatus success = true;

        // The propagation 100 / (s + 100) - 200 / (s + 200) turns the step into exp(-200 t) - exp(-100 t).
        const auto circuit = makeMatchedLine({1.0}, R"([{"poles": [[-100.0, 0.0], [-200.0, 0.0]], "residues": [[[[100.0, 0.0], [-200.0, 0.0]]]]}])");
        SystemT    system(makeSystemData(circuit.dump(), LINE_STATE));
        success *= system.allocate() == 0;

        IdaT ida(&system);
        ida.setTolerance(1.0e-7);
        ida.setMaxOrder(2);
        ida.setMaxSteps(5000);
        success *= closeSwitch(system, ida);

        const auto check = [&](double t)
        {
          const double x  = std::exp(-100.0 * std::max(0.0, t - 2.0));
          success        *= isEqual(system.getBus(3)->y().getData()[0], x * x - x, WAVE_TOLERANCE);
        };
        ida.runSimulation(5.0, 0.0007, check);

        return success.report(__func__);
      }

      /// A matched line follows its transfer function, with steps longer than its shorter travel time.
      TestOutcome lineSinusoid()
      {
        TestStatus success = true;

        auto circuit                             = makeMatchedLine({0.001, 0.125}, R"([{"D": [[0.5]]}, {"poles": [[-2.0, 0.0]], "residues": [[[[1.0, 0.0]]]]}])");
        circuit["devices"][0]["params"]["omega"] = 4.0;

        // The propagation 0.5 exp(-0.001 s) + exp(-0.125 s) / (s + 2) at s = 4j
        const double re = 0.5 * std::cos(0.004) + 0.1 * std::cos(0.5) - 0.2 * std::sin(0.5);
        const double im = -0.5 * std::sin(0.004) - 0.2 * std::cos(0.5) - 0.1 * std::sin(0.5);

        auto state                     = json::parse(R"({
          "frequency": 0.6366197723675814,
          "buses": {"1": {"v": [[1.0, 0.0]]}, "2": {"v": [[1.0, 0.0]]}},
          "devices": {"VS1": {"i": [[1.0, 0.0]]},
                      "S1": {"i12": [[1.0, 0.0]], "open": [0.0]},
                      "L1": {"i_ref1": [[2.0, 0.0]], "i_ref2": [0.0]}}
        })");
        state["buses"]["3"]["v"][0]    = {re, im};
        state["devices"]["R3"]["i"][0] = {-re, -im};
        SystemT system(makeSystemData(circuit.dump(), state.dump()));
        success *= system.allocate() == 0;

        IdaT ida(&system);
        ida.setTolerance(1.0e-7);
        ida.configureSimulation();
        ida.initializeSimulation(0.0, false);

        const auto check = [&](double t)
        {
          success *= isEqual(system.getBus(3)->y().getData()[0], re * std::cos(4.0 * t) - im * std::sin(4.0 * t), WAVE_TOLERANCE);
        };
        ida.runSimulation(2.0, 0.001, check);
        success *= ida.getStats().num_steps_ < 1000;

        return success.report(__func__);
      }

      /**
       * A source of peak voltage 2 at 4 rad/s behind conductance 1 feeds a
       * matched line, which delays the wave by a quarter of a cycle, and a
       * resistance behind a switch. The switch opens at the zero of its
       * current, where the voltage goes on with twice its slope.
       */
      TestOutcome resistanceOpens()
      {
        TestStatus success = true;

        SystemT system(makeSystemData(makeFeeder(R"({"D": [[0.5]]})").dump(), RESISTANCE_STATE));
        success *= system.allocate() == 0;

        IdaT ida(&system);
        ida.setTolerance(1.0e-6);
        success *= openSwitch(system, ida);

        const auto v1 = [](double t)
        {
          return 0.5 * (1.0 + static_cast<double>(t > 3.0 * QUARTER)) * std::cos(4.0 * t);
        };
        const auto check = [&](double t)
        {
          success *= isEqual(system.getBus(1)->y().getData()[0], v1(t), WAVE_TOLERANCE);
          success *= isEqual(system.getBus(3)->y().getData()[0], v1(t - QUARTER), WAVE_TOLERANCE);
        };
        ida.runSimulation(2.0, 0.001, check);

        return success.report(__func__);
      }

      /// The voltage of an inductance jumps to zero when its switch opens, and the line goes on with that of the source.
      TestOutcome inductanceOpens()
      {
        TestStatus success = true;

        SystemT system(makeSystemData(makeFeeder(R"({"E": [[0.25]]})").dump(), INDUCTANCE_STATE));
        success *= system.allocate() == 0;

        IdaT ida(&system);
        ida.setTolerance(1.0e-6);
        success *= openSwitch(system, ida);

        ida.runSimulation(2.0, 0.01);
        success *= isEqual(system.getBus(1)->y().getData()[0], std::cos(8.0), WAVE_TOLERANCE);
        success *= isEqual(system.getBus(2)->y().getData()[0], 0.0, WAVE_TOLERANCE);
        success *= isEqual(system.getBus(3)->y().getData()[0], std::sin(8.0), WAVE_TOLERANCE);

        return success.report(__func__);
      }

      /// No simulation starts from a state that a model rejects.
      TestOutcome inconsistentState()
      {
        TestStatus success = true;

        const std::string closed = R"("open": [0.0])";
        std::string       state  = STATE;
        state.replace(state.find(closed), closed.size(), R"("open": [1.0])");

        SystemT system(makeSystemData(CASE, state));
        success *= system.allocate() == 0;

        IdaT ida(&system);
        success *= throws<std::runtime_error>([&ida]
                                              { ida.configureSimulation(); });

        return success.report(__func__);
      }

    private:
      /// Integration errors, at most 4.2e-8
      static constexpr double TOLERANCE = 1.0e-6;

      /// Integration errors of the waves on a line, at most 5.9e-6
      static constexpr double WAVE_TOLERANCE = 1.0e-5;

      /// Quarter of a cycle at 4 rad/s
      static constexpr double QUARTER = 0.125 * std::numbers::pi;

      static constexpr double T_COMMAND = 0.5;
      static constexpr double T_ZERO    = 3.0 * std::numbers::pi / 16.0;
      static constexpr double T_CLOSE   = 1.0;
      static constexpr double T_FINAL   = 1.5;

      /// The case with the line, with the modes `tau` and `h` and a matched load
      static json makeMatchedLine(const std::vector<double>& tau, const std::string& h)
      {
        auto  circuit                  = json::parse(LINE_CASE);
        auto& devices                  = circuit["devices"];
        devices[2]["params"]["tau"]    = tau;
        devices[2]["params"]["H"]      = json::parse(h);
        devices[3]["params"]["Z"]["D"] = json::parse("[[1.0]]");
        return circuit;
      }

      /// The case with a matched line from the source to bus 3, and the impedance `z` behind the switch
      static json makeFeeder(const std::string& z)
      {
        auto  circuit                 = makeMatchedLine({QUARTER}, R"([{"D": [[1.0]]}])");
        auto& devices                 = circuit["devices"];
        devices[0]["params"]["omega"] = 4.0;
        devices[2]["ports"]["bus1"]   = 1;
        devices.push_back(json::parse(R"({"class": "LoadZ", "id": "Z2", "ports": {"bus": 2}, "params": {"num_phases": 1}})"));
        devices[4]["params"]["Z"] = json::parse(z);
        return circuit;
      }

      /// Integrate the case with the line to `T_COMMAND`, and tell the switch to open there
      static bool openSwitch(SystemT& system, IdaT& ida)
      {
        ida.configureSimulation();
        ida.initializeSimulation(0.0, false);
        ida.setStopTime(T_COMMAND);
        ida.runSimulation(T_COMMAND);
        return !system.set("Switch_S1", "open", {1.0}) && ida.restartSimulation(false) == 0;
      }

      /// Integrate the case with the line from rest to `T_CLOSE`, and close the switch there
      static bool closeSwitch(SystemT& system, IdaT& ida, double dt = 0.0)
      {
        ida.configureSimulation();
        ida.initializeSimulation(0.0, false);
        ida.setStopTime(T_CLOSE);
        ida.runSimulation(T_CLOSE, dt);
        return system.set("Switch_S1", "open", {0.0}) && ida.restartSimulation(true) == 0;
      }

      /// The case `circuit` in the given state
      static EMT::SystemModelData<double, size_t> makeSystemData(const std::string& circuit, const std::string& state)
      {
        std::istringstream case_file(circuit);
        std::istringstream state_file(state);
        auto               data = EMT::parseSystemModelData(case_file);
        EMT::applyState(state_file, data);
        return data;
      }

      static constexpr const char* CASE = R"({
        "params": {"freq_base": 60.0, "va_base": 1.0},
        "buses": [{"number": 1, "class": "Bus", "params": {"num_phases": 1, "base_voltage_kv": 1.0e-3}},
                  {"number": 2, "class": "Bus", "params": {"num_phases": 1, "base_voltage_kv": 1.0e-3}}],
        "devices": [{"class": "VoltageSource", "id": "VS1", "ports": {"bus": 1},
                     "params": {"num_phases": 1, "E": [1.4142135623730951], "phi": [0.0], "omega": 4.0, "Y": {"D": [[1.0]]}}},
                    {"class": "LoadZ", "id": "C1", "ports": {"bus": 1},
                     "params": {"num_phases": 1, "Z": {"poles": [[0.0, 0.0]], "residues": [[[[4.0, 0.0]]]]}}},
                    {"class": "Switch", "id": "S1", "ports": {"bus1": 1, "bus2": 2}, "params": {"num_phases": 1}},
                    {"class": "LoadZ", "id": "R2", "ports": {"bus": 2}, "params": {"num_phases": 1, "Z": {"D": [[1.0]]}}},
                    {"class": "LoadZ", "id": "L2", "ports": {"bus": 2}, "params": {"num_phases": 1, "Z": {"E": [[0.25]]}}}]
      })";

      /// Steady state at 4 rad/s with the switch closed
      static constexpr const char* STATE = R"({
        "frequency": 0.6366197723675814,
        "buses": {"1": {"v": [[1.0, 0.0]]}, "2": {"v": [[1.0, 0.0]]}},
        "devices": {"VS1": {"i": [[1.0, 0.0]]},
                    "C1": {"i": [[0.0, -1.0]]},
                    "S1": {"i12": [[1.0, -1.0]], "open": [0.0]},
                    "R2": {"i": [[-1.0, 0.0]]},
                    "L2": {"i": [[0.0, 1.0]]}}
      })";

      static constexpr const char* LINE_CASE = R"({
        "params": {"freq_base": 60.0, "va_base": 1.0},
        "buses": [{"number": 1, "class": "Bus", "params": {"num_phases": 1, "base_voltage_kv": 1.0e-3}},
                  {"number": 2, "class": "Bus", "params": {"num_phases": 1, "base_voltage_kv": 1.0e-3}},
                  {"number": 3, "class": "Bus", "params": {"num_phases": 1, "base_voltage_kv": 1.0e-3}}],
        "devices": [{"class": "VoltageSource", "id": "VS1", "ports": {"bus": 1},
                     "params": {"num_phases": 1, "E": [1.4142135623730951], "phi": [0.0], "omega": 0.0, "Y": {"D": [[1.0]]}}},
                    {"class": "Switch", "id": "S1", "ports": {"bus1": 1, "bus2": 2}, "params": {"num_phases": 1}},
                    {"class": "LineDistributed", "id": "L1", "ports": {"bus1": 2, "bus2": 3},
                     "params": {"num_phases": 1, "num_conductors": 1, "conductors": [1], "Yc": {"D": [[1.0]]},
                                "tau": [0.05, 0.1], "H": [{"D": [[0.25]]}, {"D": [[0.75]]}]}},
                    {"class": "LoadZ", "id": "R3", "ports": {"bus": 3}, "params": {"num_phases": 1, "Z": {"D": [[3.0]]}}}]
      })";

      /// Rest behind the open switch
      static constexpr const char* LINE_STATE = R"({
        "buses": {"1": {"v": [2.0]}, "2": {"v": [0.0]}, "3": {"v": [0.0]}},
        "devices": {"VS1": {"i": [0.0]},
                    "S1": {"i12": [0.0], "open": [1.0]},
                    "L1": {"i_ref1": [0.0], "i_ref2": [0.0]},
                    "R3": {"i": [0.0]}}
      })";

      /// Steady state at 4 rad/s with a resistance of 0.5 behind the closed switch
      static constexpr const char* RESISTANCE_STATE = R"({
        "frequency": 0.6366197723675814,
        "buses": {"1": {"v": [[0.5, 0.0]]}, "2": {"v": [[0.5, 0.0]]}, "3": {"v": [[0.0, -0.5]]}},
        "devices": {"VS1": {"i": [[1.5, 0.0]]},
                    "S1": {"i12": [[1.0, 0.0]], "open": [0.0]},
                    "L1": {"i_ref1": [[1.0, 0.0]], "i_ref2": [0.0]},
                    "R3": {"i": [[0.0, 0.5]]},
                    "Z2": {"i": [[-1.0, 0.0]]}}
      })";

      /// Steady state at 4 rad/s with an inductance of 0.25 behind the closed switch
      static constexpr const char* INDUCTANCE_STATE = R"({
        "frequency": 0.6366197723675814,
        "buses": {"1": {"v": [[0.8, 0.4]]}, "2": {"v": [[0.8, 0.4]]}, "3": {"v": [[0.4, -0.8]]}},
        "devices": {"VS1": {"i": [[1.2, -0.4]]},
                    "S1": {"i12": [[0.4, -0.8]], "open": [0.0]},
                    "L1": {"i_ref1": [[1.6, 0.8]], "i_ref2": [0.0]},
                    "R3": {"i": [[-0.4, 0.8]]},
                    "Z2": {"i": [[-0.4, 0.8]]}}
      })";
    };
  } // namespace Testing
} // namespace GridKit
