/**
 * @file EMTIntegrationTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Integration of EMT cases from a state.
 */

#pragma once

#include <cmath>
#include <cstddef>
#include <numbers>
#include <sstream>
#include <stdexcept>
#include <string>

#include <GridKit/Model/EMT/StateData.hpp>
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

        std::istringstream case_file(CASE);
        std::istringstream state_file(STATE);
        SystemT            system(EMT::parseSystemModelData(case_file));
        system.applyState(EMT::parseState(state_file));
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

      /// No simulation starts from a state that a model rejects.
      TestOutcome inconsistentState()
      {
        TestStatus success = true;

        const std::string closed = R"("open": [0.0])";
        std::string       state  = STATE;
        state.replace(state.find(closed), closed.size(), R"("open": [1.0])");

        std::istringstream case_file(CASE);
        std::istringstream state_file(state);
        SystemT            system(EMT::parseSystemModelData(case_file));
        system.applyState(EMT::parseState(state_file));
        success *= system.allocate() == 0;

        IdaT ida(&system);
        success *= throws<std::runtime_error>([&ida]
                                              { ida.configureSimulation(); });

        return success.report(__func__);
      }

    private:
      /// Integration errors, at most 4.2e-8
      static constexpr double TOLERANCE = 1.0e-6;

      static constexpr double T_COMMAND = 0.5;
      static constexpr double T_ZERO    = 3.0 * std::numbers::pi / 16.0;
      static constexpr double T_CLOSE   = 1.0;
      static constexpr double T_FINAL   = 1.5;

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
    };
  } // namespace Testing
} // namespace GridKit
