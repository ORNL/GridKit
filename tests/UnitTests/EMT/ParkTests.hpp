/**
 * @file ParkTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Residuals and steady state of the EMT Park transform.
 */

#pragma once

#include <numbers>
#include <vector>

#include <nlohmann/json.hpp>

#include "SystemCases.hpp"

namespace GridKit
{
  namespace Testing
  {
    class ParkTests : private SystemCases
    {
      using ParkT = EMT::Park<RealT, IdxT>;

    public:
      /// A bus at (0, 1, -1) has q-axis voltage 2/sqrt(3) at angle zero, and coordinates (3, 4) on a base of 5 have direction (0.6, 0.8)
      TestOutcome residual()
      {
        TestStatus success = true;

        const auto system = makeSystem(CASE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        auto v = system->bus("1").y(EMT::BusInternalVariables::v);
        v[1]   = 1.0;
        v[2]   = -1.0;

        constexpr RealT REL_TOL = 1.0e-3;
        constexpr RealT VQ      = TWO<RealT> / std::numbers::sqrt3_v<RealT>;

        // Coordinates up to 4 raise the round-off of the difference, which passes at 1e-10 and not at 1e-11
        constexpr RealT PARK_TOL = 1.0e-10;

        auto& transform = system->device<ParkT>("PK1");

        success *= system->tagDifferentiable() == 0;
        success *= transform.tag() == std::vector<bool>(4, false);

        // With no coordinates yet, the direction is the d axis
        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(transform.getResidual(EMT::ParkInternalVariables::dq), {0.0, VQ});
        success *= rowsEqual(transform.getResidual(EMT::ParkInternalVariables::axis), {1.0, 0.0});

        const auto dq  = transform.y(EMT::ParkInternalVariables::dq);
        dq[0]          = 3.0;
        dq[1]          = 4.0;
        success       *= system->evaluateResidual() == 0;
        success       *= rowsEqual(transform.getResidual(EMT::ParkInternalVariables::dq), {-3.0, VQ - 4.0});
        success       *= rowsEqual(transform.getResidual(EMT::ParkInternalVariables::axis), {0.6, 0.8});
        success       *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, PARK_TOL);

        success *= system->setAbsoluteTolerance(REL_TOL) == 0;
        success *= rowsEqual(transform.absoluteTolerance(EMT::ParkInternalVariables::dq), {5.0 * REL_TOL, 5.0 * REL_TOL});
        success *= rowsEqual(transform.absoluteTolerance(EMT::ParkInternalVariables::axis), {REL_TOL, REL_TOL});

        auto invalid                             = nlohmann::json::parse(CASE);
        invalid["devices"][0]["params"]["base"]  = 0.0;
        success                                 *= makeSystem(invalid.dump().c_str()) == nullptr;

        return success.report(__func__);
      }

      /// Park of a balanced bus whose phase a is 3 + j4, at the angle of a Pll on a bus whose phase a is 1
      TestOutcome sinusoidalState()
      {
        TestStatus success = true;

        // The angle of the Pll of bus 2 advances at the frequency
        auto data                             = nlohmann::json::parse(CASE);
        data["devices"][0]["inputs"]["theta"] = "PLL1.theta";
        data["buses"].push_back(nlohmann::json::parse(R"({"number": 2, "class": "Bus", "params": {"N": 3, "kv": 1.0}})"));
        data["devices"].push_back(nlohmann::json::parse(
            R"({"class": "Pll", "id": "PLL1", "inputs": {"v": 2}, "params": {"Kp": 0.5, "Ki": 0.25}})"));
        auto state               = nlohmann::json::parse(R"({
          "frequency": 60.0,
          "devices": {"PK1": {"dq": [3.0, 4.0], "axis": [0.6, 0.8]}, "PLL1": {"theta": [0.0], "omega": [376.99111843077515]}}
        })");
        state["buses"]["1"]["v"] = balanced(3.0, 4.0);
        state["buses"]["2"]["v"] = balanced(1.0, 0.0);

        state["devices"]["PK1"]["abc"]   = state["buses"]["1"]["v"];
        state["devices"]["PK1"]["theta"] = {0.0};
        state["devices"]["PLL1"]["v"]    = state["buses"]["2"]["v"];
        const auto system                = makeSystem(data.dump().c_str(), state);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        auto& transform = system->device<ParkT>("PK1");

        // The state is the steady state of the case
        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(system->bus("1").getResidual(EMT::BusInternalVariables::v), {0.0, 0.0, 0.0});
        success *= rowsEqual(transform.getResidual(EMT::ParkInternalVariables::dq), {0.0, 0.0}, SINUSOID_TOL);
        success *= rowsEqual(transform.getResidual(EMT::ParkInternalVariables::axis), {0.0, 0.0}, SINUSOID_TOL);

        // A dead bus has no frequency even when its reference angle advances.
        state["buses"]["1"]["v"]         = {0.0, 0.0, 0.0};
        state["devices"]["PK1"]["abc"]   = state["buses"]["1"]["v"];
        state["devices"]["PK1"]["dq"]    = {0.0, 0.0};
        state["devices"]["PK1"]["axis"]  = {1.0, 0.0};
        success                         *= makeSystem(data.dump().c_str(), state) != nullptr;

        return success.report(__func__);
      }

    private:
      /// Park of a three-phase bus voltage on a base of 5, with its angle left out
      static constexpr const char* CASE = R"({
        "params": {"freq_base": 60.0, "va_base": 1.0e6},
        "buses": [{"number": 1, "class": "Bus", "params": {"N": 3, "kv": 1.0}}],
        "devices": [{"class": "Park", "id": "PK1", "inputs": {"abc": 1}, "params": {"base": 5.0}}]
      })";
    };
  } // namespace Testing
} // namespace GridKit
