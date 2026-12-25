/**
 * @file LineDistributedTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Residuals, delays and verification of the EMT distributed line.
 */

#pragma once

#include <stdexcept>
#include <vector>

#include <nlohmann/json.hpp>

#include "SystemCases.hpp"

namespace GridKit
{
  namespace Testing
  {
    class LineDistributedTests : private SystemCases
    {
      using LineT     = EMT::LineDistributed<RealT, IdxT>;
      using Variables = EMT::LineDistributedInternalVariables;
      using DelayT    = EMT::Delay<RealT, IdxT>;

      /// One mode that swaps two conductors, with open ends that reflect the whole wave
      static constexpr const char* CASE = R"({
        "params": {"freq_base": 60.0, "va_base": 1.0},
        "buses": [{"number": 1, "class": "Bus", "params": {"N": 2, "kv": 0.001}},
                  {"number": 2, "class": "Bus", "params": {"N": 2, "kv": 0.001}}],
        "devices": [{"class": "LineDistributed", "id": "L1", "ports": {"bus1": 1, "bus2": 2},
                     "params": {"N": 2, "K": 2, "conductors": [2, 1], "Yc": {"D": [[1.0, 0.0], [0.0, 1.0]]},
                                "H": [{"tau": 0.25, "H": {"D": [[0.0, 1.0], [1.0, 0.0]]}}]}}]
      })";

      static constexpr const char* STATE = R"({
        "buses": {"1": {"v": [2.0, 1.0]}, "2": {"v": [1.0, 2.0]}},
        "devices": {"L1": {"i_ref1": [1.0, 2.0], "i_ref2": [2.0, 1.0]}}
      })";

    public:
      /// A terminal voltage away from its initial value, with steps within the delay and beyond it
      TestOutcome residual()
      {
        TestStatus success = true;

        constexpr RealT REL_TOL = 1.0e-3;

        const auto system = makeSystem(CASE, nlohmann::json::parse(STATE));

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        auto& line                             = system->device<LineT>("L1");
        auto& bus                              = system->bus("1");
        bus.y(EMT::BusInternalVariables::v)[0] = 3.0;

        success *= system->hasHistory();
        success *= rowsEqual(line.y(Variables::i_inc1), {1.0, 2.0});
        success *= rowsEqual(line.y(Variables::i_inc2), {2.0, 1.0});
        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(line.getResidual(Variables::i_ref1), {0.0, 1.0});
        success *= rowsEqual(line.getResidual(Variables::i_ref2), {0.0, 0.0});
        success *= rowsEqual(line.getResidual(Variables::i_inc1), {0.0, 0.0});
        success *= rowsEqual(bus.getResidual(EMT::BusInternalVariables::v), {0.0, 0.0});

        success *= system->setAbsoluteTolerance(REL_TOL) == 0;
        success *= rowsEqual(line.absoluteTolerance(Variables::i_ref1), {REL_TOL, REL_TOL});
        success *= rowsEqual(line.absoluteTolerance(Variables::i_inc2), {REL_TOL, REL_TOL});

        // Steps within the delay and beyond it, in both directions
        const auto nnz = system->nnz();
        for (const RealT t : {0.25, 0.5, 0.125, 0.375})
        {
          success *= jacobianMatchesResidual(*system, t, ALPHA, kTol);
          success *= system->nnz() == nnz;
        }

        return success.report(__func__);
      }

      /// Two conductors on one phase, with memory states in both operators
      TestOutcome bundled()
      {
        TestStatus success = true;

        auto  data           = nlohmann::json::parse(CASE);
        auto  state          = nlohmann::json::parse(STATE);
        auto& params         = data["devices"][0]["params"];
        params["N"]          = 1;
        params["conductors"] = {1, 1};
        for (auto& bus : data["buses"])
        {
          bus["params"]["N"] = 1;
        }
        params["Yc"]                     = nlohmann::json::parse(R"({"D": [[0.5, 0.0], [0.0, 0.5]], "poles": [[-2.0, 1.0], [-2.0, -1.0]],
          "residues": [[[[0.625, 0.0], [0.625, 0.0]], [[0.0, 0.0], [0.0, 0.0]]],
                       [[[0.0, 0.0], [0.0, 0.0]], [[0.625, 0.0], [0.625, 0.0]]]]})");
        params["H"][0]["H"]              = nlohmann::json::parse(R"({"poles": [[-2.0, 0.0]],
          "residues": [[[[0.0, 0.0]], [[2.0, 0.0]]], [[[2.0, 0.0]], [[0.0, 0.0]]]]})");
        state["buses"]["1"]["v"]         = {1.0};
        state["buses"]["2"]["v"]         = {1.0};
        state["devices"]["L1"]["i_ref1"] = {1.0, 1.0};
        state["devices"]["L1"]["i_ref2"] = {1.0, 1.0};
        const auto system                = makeSystem(data.dump().c_str(), state);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        auto& line                                          = system->device<LineT>("L1");
        system->bus("2").y(EMT::BusInternalVariables::v)[0] = 2.0;
        line.y(Variables::i_inc2)[0]                        = 3.0;

        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(system->bus("2").getResidual(EMT::BusInternalVariables::v), {1.0});
        success *= rowsEqual(line.getResidual(Variables::i_ref2), {-0.5, 0.5});
        success *= rowsEqual(line.getResidual(Variables::i_inc2), {-2.0, 0.0});
        for (const RealT t : {0.125, 0.5})
        {
          success *= jacobianMatchesResidual(*system, t, ALPHA, kTol);
        }

        return success.report(__func__);
      }

      /// Values between steps, within a step longer than the delay, and after a jump
      TestOutcome delay()
      {
        TestStatus success = true;

        DelayT             delay(0.25, 1);
        std::vector<RealT> value(1);
        const auto         accept = [&delay](RealT t, bool restart, RealT u, RealT up)
        {
          delay.accept(t, restart, std::vector{u}, std::vector{up});
        };

        // A cubic is exact between steps shorter than the delay
        delay.initialize({0.0, {{0.0, 0.0}}});
        for (const RealT t : {0.125, 0.25, 0.375, 0.5, 0.75, 1.0})
        {
          accept(t, false, t * t * t, 3.0 * t * t);
          const RealT u  = std::max(0.0, t - 0.25);
          success       *= delay.read(t, value) == 0.0;
          success       *= isEqual(value[0], u * u * u);
        }

        // A step of twice the delay reads the parabola through its trial value, and a retry reads the steps again
        success *= isEqual(delay.read(1.5, value), 0.25);
        success *= isEqual(value[0], 1.125);
        success *= delay.read(1.0, value) == 0.0;
        success *= isEqual(value[0], 0.421875);

        // A jump of the input arrives after the delay
        accept(1.0, true, 4.0, 0.0);
        success *= isEqual(delay.nextArrival(), 1.25);
        success *= delay.read(1.25, value) == 0.0;
        success *= isEqual(value[0], 1.0);
        success *= delay.applyArrival(1.25);
        success *= delay.read(1.25, value) == 0.0;
        success *= isEqual(value[0], 4.0);

        success *= throws<std::logic_error>([&]
                                            { accept(0.5, false, 0.0, 0.0); });

        return success.report(__func__);
      }

      /// A line whose operators are missing, of the wrong size or not stable and proper fails verification
      TestOutcome invalidData()
      {
        TestStatus success = true;

        const auto invalid = [](auto change)
        {
          auto data = nlohmann::json::parse(CASE);
          change(data["devices"][0]["params"]);
          return makeSystem(data.dump().c_str()) == nullptr;
        };

        success *= invalid([](auto& params)
                           { params["conductors"] = {1, 1}; });
        success *= invalid([](auto& params)
                           { params["H"] = nlohmann::json::array(); });
        success *= invalid([](auto& params)
                           { params["H"][0]["tau"] = 0.0; });
        success *= invalid([](auto& params)
                           { params["H"][0]["H"]["D"] = {{1.0}}; });
        success *= invalid([](auto& params)
                           { params["H"][0]["H"]["E"] = {{1.0, 0.0}, {0.0, 0.0}}; });
        success *= invalid([](auto& params)
                           { params["Yc"] = nlohmann::json::parse(R"({"poles": [[1.0, 0.0]], "residues": [[[[1.0, 0.0]], [[0.0, 0.0]]], [[[0.0, 0.0]], [[1.0, 0.0]]]]})"); });

        auto state                        = nlohmann::json::parse(STATE);
        state["devices"]["L1"]["i_ref1"]  = {0.0, 2.0};
        success                          *= failsInitialization(CASE, state);

        return success.report(__func__);
      }
    };
  } // namespace Testing
} // namespace GridKit
