/**
 * @file LineDistributedTests.hpp
 * @brief EMT distributed line and transport delay tests.
 */

#pragma once

#include <GridKit/Model/EMT/Operators/Shift/Delay/Delay.hpp>

#include "SystemCases.hpp"

namespace GridKit
{
  namespace Testing
  {
    class LineDistributedTests : private SystemCases
    {
      using LineT     = EMT::LineDistributed<RealT, IdxT>;
      using Variables = EMT::LineDistributedInternalVariables;
      using Outputs   = EMT::LineDistributedOutputs;
      using DelayT    = EMT::Delay<RealT, IdxT>;

      // One full-rank mode swaps the two conductors. The open ends reflect the entire incident wave.
      static constexpr const char* CASE = R"({
        "params": {"freq_base": 60.0, "va_base": 1.0},
        "buses": [{"number": 1, "class": "Bus", "params": {"N": 2, "kv": 0.001}},
                  {"number": 2, "class": "Bus", "params": {"N": 2, "kv": 0.001}}],
        "devices": [{"class": "LineDistributed", "id": "L1", "buses": {"bus1": 1, "bus2": 2},
                     "params": {"N": 2, "K": 2, "conductors": [2, 1], "Yc": {"D": [[1, 0], [0, 1]]},
                                "H": {"K": 2, "modes": [{"tau": 0.25, "H": {"D": [[0, 1], [1, 0]]}}]}}}]
      })";

      static constexpr const char* STATE = R"({
        "buses": {"1": {"v": [2, 1]}, "2": {"v": [1, 2]}},
        "devices": {"L1": {"i_ref1": [1, 2], "i_ref2": [2, 1]}}
      })";

    public:
      TestOutcome residual()
      {
        TestStatus success  = true;
        const auto system   = makeSystem(CASE, nlohmann::json::parse(STATE));
        success            *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }
        auto& line                              = system->device<LineT>("L1");
        auto& bus                               = system->bus("1");
        bus.y(EMT::BusInternalVariables::v)[0]  = 3.0;
        success                                *= system->hasHistory();
        success                                *= system->evaluateResidual() == 0;
        success                                *= rowsEqual(line.getResidual(Variables::i_ref1), {0.0, 2.0});
        success                                *= rowsEqual(line.getResidual(Variables::i_ref2), {0.0, 0.0});
        success                                *= rowsEqual(bus.getResidual(EMT::BusInternalVariables::v), {-1.0, 0.0});
        success                                *= line.evaluateOutputs() == 0;
        success                                *= rowsEqual(line.getOutput(Outputs::i_c1), {1.0, 3.0});
        success                                *= rowsEqual(line.getOutput(Outputs::i_inc1), {1.0, 2.0});
        success                                *= rowsEqual(line.getOutput(Outputs::i_inc2), {2.0, 1.0});

        // Trial times in both directions across the end of the accepted history.
        const auto nnz = system->nnz();
        for (RealT t : {0.25, 0.5, 0.125, 0.375})
        {
          success *= jacobianMatchesResidual(*system, t, ALPHA, kTol);
          success *= system->nnz() == nnz;
        }
        return success.report(__func__);
      }

      TestOutcome bundled()
      {
        TestStatus success   = true;
        auto       data      = nlohmann::json::parse(CASE);
        auto       state     = nlohmann::json::parse(STATE);
        auto&      params    = data["devices"][0]["params"];
        params["N"]          = 1;
        params["conductors"] = {1, 1};
        for (auto& bus : data["buses"])
        {
          bus["params"]["N"] = 1;
        }
        state["buses"]["1"]["v"]          = {1};
        state["buses"]["2"]["v"]          = {1};
        state["devices"]["L1"]["i_ref1"]  = {1, 1};
        state["devices"]["L1"]["i_ref2"]  = {1, 1};
        params["Yc"]                      = nlohmann::json::parse(R"({"D": [[0.5, 0], [0, 0.5]], "poles": [[-2, 1], [-2, -1]],
          "residues": [[[[0.625, 0], [0.625, 0]], [[0, 0], [0, 0]]], [[[0, 0], [0, 0]], [[0.625, 0], [0.625, 0]]]]})");
        params["H"]["modes"][0]["H"]      = nlohmann::json::parse(R"({"poles": [[-2, 0]],
          "residues": [[[[0, 0]], [[2, 0]]], [[[2, 0]], [[0, 0]]]]})");
        const auto system                 = makeSystem(data.dump().c_str(), state);
        success                          *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }
        system->bus("2").y(EMT::BusInternalVariables::v)[0]  = 2.0;
        success                                             *= system->evaluateResidual() == 0;
        success                                             *= rowsEqual(system->bus("2").getResidual(EMT::BusInternalVariables::v), {-1.0});
        success                                             *= rowsEqual(system->device("L1").getResidual(Variables::i_ref2), {1.0, 1.0});
        success                                             *= jacobianMatchesResidual(*system, 0.5, ALPHA, kTol);
        success                                             *= system->setAbsoluteTolerance(1.e-5) == 0;
        success                                             *= rowsEqual(system->device("L1").absoluteTolerance(Variables::i_ref1), {1.e-5, 1.e-5});
        return success.report(__func__);
      }

      TestOutcome delay()
      {
        TestStatus success = true;
        DelayT     delay(0.25);
        delay.initialize({0, {{0, 0}}});
        RealT value[1];
        // A cubic is exact between knots even as the history wraps.
        for (RealT t : {0.1, 0.24, 0.39, 0.55, 0.79, 1.0})
        {
          delay.accept(t, false, [&](IdxT)
                       { return DelayT::Sample{t * t * t, 3 * t * t}; });
          success      *= delay.read(t, value) == 0;
          const auto u  = std::max(0., t - 0.25);
          success      *= isEqual(value[0], u * u * u, kTol);
        }
        // A long trial includes the unknown endpoint. A retry can still read an older bracket.
        success *= isEqual(delay.read(1.5, value), 0.25);
        success *= isEqual(value[0], 1.125);
        success *= delay.read(1., value) == 0;
        success *= isEqual(value[0], 0.75 * 0.75 * 0.75, kTol);
        delay.accept(1., true, [](IdxT)
                     { return DelayT::Sample{4., 0.}; });
        success *= isEqual(delay.nextArrival(), 1.25);
        success *= delay.read(1.25, value) == 0 && isEqual(value[0], 1.);
        delay.applyArrival(1.25);
        success *= delay.read(1.25, value) == 0 && isEqual(value[0], 4.);
        return success.report(__func__);
      }

      TestOutcome invalidData()
      {
        TestStatus success                = true;
        auto       data                   = nlohmann::json::parse(CASE);
        auto&      params                 = data["devices"][0]["params"];
        auto&      mode                   = params["H"]["modes"][0];
        mode["tau"]                       = 0;
        success                          *= !makeSystem(data.dump().c_str());
        mode["tau"]                       = 0.25;
        mode["H"]["E"]                    = {{1, 0}, {0, 0}};
        success                          *= !makeSystem(data.dump().c_str());
        mode["H"]["E"]                    = {{0, 0}, {0, 0}};
        mode["H"]["D"]                    = {{1}};
        success                          *= !makeSystem(data.dump().c_str());
        params["H"]["modes"]              = nlohmann::json::array();
        success                          *= !makeSystem(data.dump().c_str());
        auto state                        = nlohmann::json::parse(STATE);
        state["devices"]["L1"]["i_ref1"]  = {0, 2};
        success                          *= failsInitialization(CASE, state);
        return success.report(__func__);
      }
    };
  } // namespace Testing
} // namespace GridKit
