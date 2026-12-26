/**
 * @file LineLumpedTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Residuals, steady state and verification of the EMT lumped line.
 */

#pragma once

#include <vector>

#include <nlohmann/json.hpp>

#include "SystemCases.hpp"

namespace GridKit
{
  namespace Testing
  {
    class LineLumpedTests : private SystemCases
    {
      using LineLumpedT = EMT::LineLumped<RealT, IdxT>;
      using LoadZT      = EMT::LoadZ<RealT, IdxT>;

    public:
      /// Series resistance 1 and shunt conductance 0.5 between single-phase buses
      TestOutcome residual()
      {
        TestStatus success = true;

        constexpr const char* CASE = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 1, "kv": 1.0}},
                    {"number": 2, "class": "Bus", "params": {"N": 1, "kv": 1.0}}],
          "devices": [{"class": "LineLumped", "id": "L1", "ports": {"bus1": 1, "bus2": 2},
                       "params": {"N": 1, "K": 1, "conductors": [1], "dx": 2.0, "Zp": {"D": [[0.5]]}, "Yp": {"D": [[0.25]]}}}]
        })";

        const auto system = makeSystem(CASE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        auto& line = system->device<LineLumpedT>("L1");

        system->bus("1").y(EMT::BusInternalVariables::v)[0]              = 2.0;
        system->bus("2").y(EMT::BusInternalVariables::v)[0]              = 1.0;
        system->device("L1").y(EMT::LineLumpedInternalVariables::i12)[0] = 0.5;

        // Half of the shunt conductance, 0.25, draws from each bus
        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(system->bus("1").getResidual(EMT::BusInternalVariables::v), {-1.0});
        success *= rowsEqual(system->bus("2").getResidual(EMT::BusInternalVariables::v), {0.25});
        success *= rowsEqual(line.getResidual(EMT::LineLumpedInternalVariables::i12), {-0.5});
        success *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, kTol);

        // A line without a shunt admittance injects only its series current
        auto series = nlohmann::json::parse(CASE);
        series["devices"][0]["params"].erase("Yp");
        const auto series_system = makeSystem(series.dump().c_str());

        success *= series_system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        series_system->bus("1").y(EMT::BusInternalVariables::v)[0]              = 2.0;
        series_system->bus("2").y(EMT::BusInternalVariables::v)[0]              = 1.0;
        series_system->device("L1").y(EMT::LineLumpedInternalVariables::i12)[0] = 0.5;

        success *= series_system->size() == 3;
        success *= series_system->evaluateResidual() == 0;
        success *= rowsEqual(series_system->bus("1").getResidual(EMT::BusInternalVariables::v), {-0.5});
        success *= rowsEqual(series_system->bus("2").getResidual(EMT::BusInternalVariables::v), {0.5});
        success *= jacobianMatchesResidual(*series_system, ZERO<RealT>, ALPHA, kTol);

        series["devices"][0]["params"]["conductors"]  = {1.5};
        success                                      *= rejected(series.dump().c_str());

        // A capacitive shunt tags the voltages at both terminals.
        auto capacitive                                = nlohmann::json::parse(CASE);
        capacitive["devices"][0]["params"]["Yp"]["E"]  = {{0.125}};
        const auto shunted                             = makeSystem(capacitive.dump().c_str());
        success                                       *= shunted != nullptr;
        if (shunted)
        {
          success *= shunted->tagDifferentiable() == 0;
          success *= shunted->tag() == std::vector<bool>{true, true, false};
        }

        return success.report(__func__);
      }

      /// Two conductors on one phase, each of series resistance 1, with a shunt admittance of 0.75 + 2/(s + 4) at each terminal
      TestOutcome bundled()
      {
        TestStatus success = true;

        constexpr const char* CASE = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 1, "kv": 1.0}},
                    {"number": 2, "class": "Bus", "params": {"N": 1, "kv": 1.0}}],
          "devices": [{"class": "LineLumped", "id": "L1", "ports": {"bus1": 1, "bus2": 2},
                       "params": {"N": 1, "K": 2, "conductors": [1, 1], "dx": 2.0,
                                  "Zp": {"D": [[0.5, 0.0], [0.0, 0.5]]},
                                  "Yp": {"D": [[0.25, 0.125], [0.125, 0.25]], "poles": [[-4.0, 0.0]],
                                         "residues": [[[[0.5, 0.0]], [[0.5, 0.0]]], [[[0.5, 0.0]], [[0.5, 0.0]]]]}}}]
        })";

        const auto system = makeSystem(CASE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        auto& line = system->device<LineLumpedT>("L1");

        system->bus("1").y(EMT::BusInternalVariables::v)[0]              = 1.0;
        system->bus("2").y(EMT::BusInternalVariables::v)[0]              = 0.5;
        system->device("L1").y(EMT::LineLumpedInternalVariables::i12)[0] = 0.25;
        line.y(EMT::LineLumpedInternalVariables::i12)[1]                 = -0.5;
        line.y(EMT::LineLumpedInternalVariables::y1)[0]                  = -0.125;
        line.y(EMT::LineLumpedInternalVariables::y2)[0]                  = 0.25;

        // The conductors share the voltage and the memory state of their phase at each terminal
        success *= system->size() == 6;
        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(system->bus("1").getResidual(EMT::BusInternalVariables::v), {-0.25});
        success *= rowsEqual(system->bus("2").getResidual(EMT::BusInternalVariables::v), {-1.125});
        success *= rowsEqual(line.getResidual(EMT::LineLumpedInternalVariables::i12), {-0.25, -1.0});
        success *= rowsEqual(line.getResidual(EMT::LineLumpedInternalVariables::y1), {1.5});
        success *= rowsEqual(line.getResidual(EMT::LineLumpedInternalVariables::y2), {-0.5});
        success *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, kTol);

        return success.report(__func__);
      }

      /// Line of series impedance 0.5 s between loads of impedance 4/s on single-phase buses, which resonate at 4 rad/s
      TestOutcome sinusoidalState()
      {
        TestStatus success = true;

        constexpr const char* CASE = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 1, "kv": 1.0}},
                    {"number": 2, "class": "Bus", "params": {"N": 1, "kv": 1.0}}],
          "devices": [{"class": "LoadZ", "id": "C1", "ports": {"bus": 1},
                       "params": {"N": 1, "Z": {"poles": [[0.0, 0.0]], "residues": [[[[4.0, 0.0]]]]}}},
                      {"class": "LineLumped", "id": "L1", "ports": {"bus1": 1, "bus2": 2},
                       "params": {"N": 1, "K": 1, "conductors": [1], "dx": 2.0, "Zp": {"E": [[0.25]]}}},
                      {"class": "LoadZ", "id": "C2", "ports": {"bus": 2},
                       "params": {"N": 1, "Z": {"poles": [[0.0, 0.0]], "residues": [[[[4.0, 0.0]]]]}}}]
        })";

        // Current 1 + j from the load at bus 1, along the line and into the load at bus 2
        auto state         = nlohmann::json::parse(R"({
          "buses": {"1": {"v": [[-1.0, 1.0]]}, "2": {"v": [[1.0, -1.0]]}},
          "devices": {"C1": {"i": [[1.0, 1.0]]},
                      "L1": {"i12": [[1.0, 1.0]]},
                      "C2": {"i": [[-1.0, -1.0]]}}
        })");
        state["frequency"] = FREQUENCY;

        const auto system = makeSystem(CASE, state);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        auto& line = system->device<LineLumpedT>("L1");

        const auto current  = line.y(EMT::LineLumpedInternalVariables::i12);
        success            *= system->tagDifferentiable() == 0;
        success            *= system->tag()[static_cast<size_t>(current.data() - system->y().getData())];

        // The state is the steady state of the case
        success *= rowsEqual(line.yp(EMT::LineLumpedInternalVariables::i12), {-4.0});
        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(system->bus("1").getResidual(EMT::BusInternalVariables::v), {0.0});
        success *= rowsEqual(system->bus("2").getResidual(EMT::BusInternalVariables::v), {0.0});
        success *= rowsEqual(line.getResidual(EMT::LineLumpedInternalVariables::i12), {0.0});
        for (const char* id : {"C1", "C2"})
        {
          auto& load  = system->device<LoadZT>(id);
          success    *= rowsEqual(load.getResidual(EMT::LoadZInternalVariables::i), {0.0});
          success    *= rowsEqual(load.getResidual(EMT::LoadZInternalVariables::z), {0.0});
        }

        auto shunted                                                  = nlohmann::json::parse(CASE);
        shunted["devices"][1]["params"]["Yp"]["E"]                    = {{0.125}};
        shunted["devices"][0]["params"]["Z"]["residues"][0][0][0][0]  = 8.0;
        shunted["devices"][2]["params"]["Z"]["residues"][0][0][0][0]  = 8.0;
        state["devices"]["C1"]["i"]                                   = {{0.5, 0.5}};
        state["devices"]["C2"]["i"]                                   = {{-0.5, -0.5}};
        success                                                      *= makeSystem(shunted.dump().c_str(), state) != nullptr;
        state["devices"]["L1"]["i12"][0][1]                           = 0.5;
        success                                                      *= failsInitialization(shunted.dump().c_str(), state);
        state["devices"]["L1"]["z"]                                   = {0.0};
        success                                                      *= rejectedState(CASE, state);
        return success.report(__func__);
      }

      /// A line whose conductors or operators do not match its phase and conductor counts fails verification
      TestOutcome invalidData()
      {
        TestStatus success = true;

        static constexpr const char* CASE = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 1, "kv": 1.0}},
                    {"number": 2, "class": "Bus", "params": {"N": 1, "kv": 1.0}}],
          "devices": [{"class": "LineLumped", "id": "L1", "ports": {"bus1": 1, "bus2": 2},
                       "params": {"N": 1, "K": 1, "conductors": [1], "dx": 2.0, "Zp": {"D": [[0.5]]}, "Yp": {"D": [[0.25]]}}}]
        })";

        const auto invalid = [](auto change)
        {
          auto line = nlohmann::json::parse(CASE);
          change(line["devices"][0]["params"]);
          return makeSystem(line.dump().c_str()) == nullptr;
        };

        success *= makeSystem(CASE) != nullptr;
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
    };
  } // namespace Testing
} // namespace GridKit
