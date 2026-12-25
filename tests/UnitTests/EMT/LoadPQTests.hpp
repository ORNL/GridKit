/**
 * @file LoadPQTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Residuals and steady state of the EMT constant-power load.
 */

#pragma once

#include <array>
#include <numbers>

#include <nlohmann/json.hpp>

#include "SystemCases.hpp"

namespace GridKit
{
  namespace Testing
  {
    class LoadPQTests : private SystemCases
    {
      using LoadT     = EMT::LoadPQ<RealT, IdxT>;
      using Variables = EMT::LoadPQInternalVariables;

      static constexpr const char* CASE = R"({
        "params": {"freq_base": 60.0, "va_base": 2.0},
        "buses": [{"number": 1, "class": "Bus", "params": {"N": 3, "kv": 0.001}}],
        "devices": [{"class": "LoadPQ", "id": "LD1", "ports": {"bus": 1},
                     "params": {"P": 2.0, "Q": 1.0, "Vmin": 1.0, "Tv": 0.5}}]
      })";

    public:
      /// Voltages with a zero sequence, which draws no current
      TestOutcome residual()
      {
        TestStatus success = true;

        constexpr RealT REL_TOL = 1.0e-3;

        const auto system = makeSystem(CASE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        auto& load = system->device<LoadT>("LD1");
        std::ranges::copy(std::array{3.0, 0.0, 0.0}, system->bus("1").y(EMT::BusInternalVariables::v).begin());
        load.y(Variables::vms)[0] = 4.0;
        load.y(Variables::i)[0]   = 0.5;

        constexpr RealT QUADRATURE = 0.25 * std::numbers::sqrt3_v<RealT>;

        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(load.getResidual(Variables::i), {-1.5, 0.5 + QUADRATURE, 0.5 - QUADRATURE});
        success *= rowsEqual(load.getResidual(Variables::vms), {2.0});
        success *= rowsEqual(system->bus("1").getResidual(EMT::BusInternalVariables::v), {0.5, 0.0, 0.0});
        success *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, kTol);

        success *= system->setAbsoluteTolerance(REL_TOL) == 0;
        success *= rowsEqual(load.absoluteTolerance(Variables::i), {2.0 * REL_TOL, 2.0 * REL_TOL, 2.0 * REL_TOL});
        success *= rowsEqual(load.absoluteTolerance(Variables::vms), {REL_TOL});

        // Below Vmin the load is an impedance
        load.y(Variables::vms)[0]  = 0.25;
        success                   *= system->evaluateResidual() == 0;
        success                   *= rowsEqual(load.getResidual(Variables::i), {-4.5, 2.0 + 4.0 * QUADRATURE, 2.0 - 4.0 * QUADRATURE}, kTol);

        return success.report(__func__);
      }

      /// A negative load feeds a resistor
      TestOutcome sinusoidalState()
      {
        TestStatus success = true;

        auto data                         = nlohmann::json::parse(CASE);
        data["devices"][0]["params"]["P"] = -6.0;
        data["devices"][0]["params"]["Q"] = 0.0;
        data["devices"].push_back(nlohmann::json::parse(
            R"({"class": "LoadZ", "id": "R1", "ports": {"bus": 1}, "params": {"N": 3, "Z": {"D": [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]}}})"));
        nlohmann::json state;
        state["frequency"]           = FREQUENCY;
        state["buses"]["1"]["v"]     = balanced(2.0, 0.0);
        state["devices"]["LD1"]["i"] = balanced(2.0, 0.0);
        state["devices"]["R1"]["i"]  = balanced(-2.0, 0.0);
        const auto system            = makeSystem(data.dump().c_str(), state);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        success *= system->evaluateResidual() == 0;
        success *= atRest<Variables>(system->device<LoadT>("LD1"), SINUSOID_TOL);

        state["devices"]["LD1"]["i"]  = balanced(1.0, 0.0);
        state["devices"]["R1"]["i"]   = balanced(-1.0, 0.0);
        success                      *= failsInitialization(data.dump().c_str(), state);

        return success.report(__func__);
      }
    };
  } // namespace Testing
} // namespace GridKit
