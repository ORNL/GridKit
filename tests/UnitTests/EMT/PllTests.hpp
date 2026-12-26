/**
 * @file PllTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Residuals and steady state of the EMT phase-locked loop.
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
    class PllTests : private SystemCases
    {
      using PllT = EMT::Pll<RealT, IdxT>;

    public:
      /// Pll at angle zero on a three-phase bus at (0, 1, -1), whose q-axis voltage is 2/sqrt(3)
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

        auto& pll                                  = system->device<PllT>("PLL1");
        pll.y(EMT::PllInternalVariables::x)[0]     = 0.5;
        pll.y(EMT::PllInternalVariables::omega)[0] = 0.25;

        constexpr RealT REL_TOL = 1.0e-3;
        constexpr RealT VQ      = TWO<RealT> / std::numbers::sqrt3_v<RealT>;

        // The frequency base raises the round-off of the difference, which passes at 1e-8 and not at 1e-9
        constexpr RealT PLL_TOL = 1.0e-8;

        // Three bus voltages and the variables of the Pll, whose angle and integrator state are differential
        success *= system->size() == 6;
        success *= system->tagDifferentiable() == 0;
        success *= system->tag() == std::vector<bool>{false, false, false, true, true, false};

        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(system->bus("1").getResidual(EMT::BusInternalVariables::v), {0.0, 0.0, 0.0});
        success *= rowsEqual(pll.getResidual(EMT::PllInternalVariables::theta), {0.25});
        success *= rowsEqual(pll.getResidual(EMT::PllInternalVariables::x), {0.25 * VQ});
        success *= rowsEqual(pll.getResidual(EMT::PllInternalVariables::omega), {OMEGA_BASE + 0.5 * VQ + 0.25});
        success *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, PLL_TOL);

        success *= system->setAbsoluteTolerance(REL_TOL) == 0;
        success *= rowsEqual(pll.absoluteTolerance(EMT::PllInternalVariables::theta), {REL_TOL});
        success *= rowsEqual(pll.absoluteTolerance(EMT::PllInternalVariables::omega), {REL_TOL * OMEGA_BASE});

        return success.report(__func__);
      }

      /// Pll on a balanced bus of peak voltage 2 at the frequency base, with its angle on phase a
      TestOutcome sinusoidalState()
      {
        TestStatus success = true;

        constexpr RealT SQRT3 = std::numbers::sqrt3_v<RealT>;

        auto state                         = nlohmann::json::parse(R"({
          "frequency": 60.0,
          "buses": {"1": {"v": [[2.0, 0.0]]}},
          "devices": {"PLL1": {"theta": [0.0]}}
        })");
        state["buses"]["1"]["v"][1]        = {-1.0, -SQRT3};
        state["buses"]["1"]["v"][2]        = {-1.0, SQRT3};
        state["devices"]["PLL1"]["omega"]  = {OMEGA_BASE};
        const auto system                  = makeSystem(CASE, state);
        state["devices"]["PLL1"]["omega"]  = {OMEGA_BASE + 1};
        success                           *= failsInitialization(CASE, state);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        // The angle advances at the frequency
        auto& pll  = system->device<PllT>("PLL1");
        success   *= rowsEqual(pll.yp(EMT::PllInternalVariables::theta), {OMEGA_BASE});
        success   *= rowsEqual(pll.y(EMT::PllInternalVariables::omega), {OMEGA_BASE});

        return success.report(__func__);
      }

    private:
      static constexpr RealT OMEGA_BASE = TWO<RealT> * std::numbers::pi_v<RealT> * 60.0;

      /// Pll on a three-phase bus
      static constexpr const char* CASE = R"({
        "params": {"freq_base": 60.0, "va_base": 1.0e6},
        "buses": [{"number": 1, "class": "Bus", "params": {"N": 3, "kv": 1.0}}],
        "devices": [{"class": "Pll", "id": "PLL1", "ports": {"bus": 1}, "params": {"Kp": 0.5, "Ki": 0.25}}]
      })";
    };
  } // namespace Testing
} // namespace GridKit
