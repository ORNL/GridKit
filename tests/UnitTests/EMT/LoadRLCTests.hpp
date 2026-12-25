/**
 * @file LoadRLCTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Residuals, data checks and steady state of the EMT parallel RLC load.
 */

#pragma once

#include <array>
#include <initializer_list>
#include <vector>

#include <nlohmann/json.hpp>

#include "SystemCases.hpp"

namespace GridKit
{
  namespace Testing
  {
    class LoadRLCTests : private SystemCases
    {
      using LoadRLCT = EMT::LoadRLC<RealT, IdxT>;
      using Monitors = EMT::LoadRLCMonitorableVariables;

    public:
      /// All eight combinations of R, L and C on one bus
      TestOutcome residual()
      {
        TestStatus success = true;

        constexpr const char* CASE = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 8, "kv": 1.0}}],
          "devices": [{"class": "LoadRLC", "id": "LD1", "ports": {"bus": 1},
                       "params": {"N": 8, "R": [2, 4, null, null, 5, null, 2, null],
                                          "L": [3, null, null, 2, 4, null, null, 6],
                                          "C": [null, null, null, null, 2, 3, 4, 5]}}]
        })";

        const auto system = makeSystem(CASE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        constexpr RealT REL_TOL = 1.0e-3;

        // Voltages up to 16 raise the round-off of the difference, which passes at 1e-10 and not at 1e-11
        constexpr RealT LOAD_TOL = 1.0e-10;

        auto& load = system->device<LoadRLCT>("LD1");

        const std::array<RealT, 8> v{2, 4, 6, 8, 10, 12, 14, 16};
        const std::array<RealT, 4> i_l{1, -4, -1, 2};
        std::ranges::copy(v, system->bus("1").y(EMT::BusInternalVariables::v).begin());
        std::ranges::copy(i_l, load.y(EMT::LoadRLCInternalVariables::i_l).begin());

        // One inductor current for each of the four phases with an inductor
        success *= system->size() == 12;
        success *= system->tagDifferentiable() == 0;
        success *= system->tag() == std::vector<bool>{false, false, false, false, true, true, true, true, true, true, true, true};
        success *= load.yp().setToConst(0.5) == 0;
        success *= system->bus("1").yp().setToConst(0.25) == 0;
        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(load.getResidual(EMT::LoadRLCInternalVariables::i_l), {3.5, 9.0, 12.0, 19.0});
        success *= rowsEqual(system->bus("1").getResidual(EMT::BusInternalVariables::v), {0.0, -1.0, 0.0, -4.0, -3.5, -0.75, -8.0, 0.75});
        success *= monitorEquals(load, Monitors::i_l, {1.0, -4.0, -1.0, 2.0});
        success *= monitorEquals(load, Monitors::i, {0.0, -1.0, 0.0, -4.0, -3.5, -0.75, -8.0, 0.75});
        success *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, LOAD_TOL);

        success *= system->setAbsoluteTolerance(REL_TOL) == 0;
        success *= rowsEqual(load.absoluteTolerance(EMT::LoadRLCInternalVariables::i_l), {1.0, 1.0, 1.0, 1.0});

        return success.report(__func__);
      }

      /// A load whose arrays do not have N entries, or contain an entry that is not positive, fails verification
      TestOutcome invalidData()
      {
        TestStatus success = true;

        static constexpr const char* CASE = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 1, "kv": 1.0}}],
          "devices": [{"class": "LoadRLC", "id": "LD1", "ports": {"bus": 1}, "params": {"N": 1, "R": [2.0]}}]
        })";

        const auto invalid = [](auto change)
        {
          auto load = nlohmann::json::parse(CASE);
          change(load["devices"][0]["params"]);
          return makeSystem(load.dump().c_str()) == nullptr;
        };

        success *= makeSystem(CASE) != nullptr;
        const LoadRLCT empty(EMT::LoadRLCData<RealT, IdxT>{});
        success *= !empty.verify().passed();
        success *= invalid([](auto& params)
                           { params["R"] = {2.0, 2.0}; });
        success *= invalid([](auto& params)
                           { params["L"] = nlohmann::json::array(); });
        success *= invalid([](auto& params)
                           { params["R"] = {0.0}; });
        success *= invalid([](auto& params)
                           { params["L"] = {-1.0}; });
        success *= invalid([](auto& params)
                           { params["C"] = {0.0}; });

        return success.report(__func__);
      }

      /// An inductor of 0.25 H and a capacitor of 0.25 F exchange a sinusoidal current, so each of two loads injects none
      TestOutcome sinusoidalState()
      {
        TestStatus success = true;

        constexpr const char* CASE = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 1, "kv": 1.0}}],
          "devices": [{"class": "LoadRLC", "id": "LD1", "ports": {"bus": 1}, "params": {"N": 1, "L": [0.25], "C": [0.25]}},
                      {"class": "LoadRLC", "id": "LD2", "ports": {"bus": 1}, "params": {"N": 1, "L": [0.25], "C": [0.25]}}]
        })";

        // Inductor current 1 + j, which the capacitor takes
        auto state         = nlohmann::json::parse(R"({
          "buses": {"1": {"v": [[1.0, -1.0]]}},
          "devices": {"LD1": {"i": [[0.0, 0.0]]}, "LD2": {"i": [[0.0, 0.0]]}}
        })");
        state["frequency"] = FREQUENCY;

        const auto system = makeSystem(CASE, state);

        // Currents that balance at the bus but not in the branches of each load
        state["devices"]["LD1"]["i"][0]  = {1.0, 0.0};
        state["devices"]["LD2"]["i"][0]  = {-1.0, 0.0};
        success                         *= failsInitialization(CASE, state);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        auto& load = system->device<LoadRLCT>("LD1");

        // The state is the steady state of the case
        success *= rowsEqual(load.yp(EMT::LoadRLCInternalVariables::i_l), {-4.0});
        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(system->bus("1").getResidual(EMT::BusInternalVariables::v), {0.0});
        success *= rowsEqual(load.getResidual(EMT::LoadRLCInternalVariables::i_l), {0.0});
        success *= monitorEquals(load, Monitors::i_l, {1.0});
        success *= monitorEquals(load, Monitors::i, {0.0});

        return success.report(__func__);
      }

      /// Constant current of 0.5 A from the inductor of one load to that of another
      TestOutcome constantState()
      {
        TestStatus success = true;

        constexpr const char* CASE = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 1, "kv": 1.0}}],
          "devices": [{"class": "LoadRLC", "id": "LD1", "ports": {"bus": 1}, "params": {"N": 1, "L": [0.25]}},
                      {"class": "LoadRLC", "id": "LD2", "ports": {"bus": 1}, "params": {"N": 1, "L": [0.25]}}]
        })";

        auto state = nlohmann::json::parse(R"({
          "buses": {"1": {"v": [0.0]}},
          "devices": {"LD1": {"i": [0.5]}, "LD2": {"i": [-0.5]}}
        })");

        const auto system = makeSystem(CASE, state);

        // An inductor has no voltage at DC
        state["buses"]["1"]["v"]  = {0.5};
        success                  *= failsInitialization(CASE, state);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        auto& load  = system->device<LoadRLCT>("LD1");
        success    *= rowsEqual(load.y(EMT::LoadRLCInternalVariables::i_l), {0.5});
        success    *= rowsEqual(load.yp(EMT::LoadRLCInternalVariables::i_l), {0.0});

        return success.report(__func__);
      }

    private:
      static bool monitorEquals(const LoadRLCT& load, Monitors monitor, std::initializer_list<RealT> expected)
      {
        const auto&        monitored = load.monitored(monitor);
        std::vector<RealT> values(monitored.size);
        for (IdxT entry = 0; entry < monitored.size; ++entry)
        {
          values[entry] = monitored.value(entry);
        }
        return rowsEqual(values, expected);
      }
    };
  } // namespace Testing
} // namespace GridKit
