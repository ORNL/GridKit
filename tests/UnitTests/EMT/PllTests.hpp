/**
 * @file PllTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Residuals, output and steady state of the EMT phase-locked loop.
 */

#pragma once

#include <limits>
#include <numbers>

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

        setVariables(*system);
        constexpr RealT VQ         = TWO<RealT> / std::numbers::sqrt3_v<RealT>;
        constexpr RealT OMEGA_BASE = TWO<RealT> * std::numbers::pi_v<RealT> * 60.0;

        // The frequency base raises the round-off of the difference, which passes at 1e-8 and not at 1e-9
        constexpr RealT PLL_TOL = 1.0e-8;

        auto& pll = system->device<PllT>("PLL1");

        // The frequency is an output, which nothing here reads
        success *= system->size() == 5;
        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(system->bus("1").getResidual(EMT::BusInternalVariables::v), {0.0, 0.0, 0.0});
        success *= rowsEqual(pll.getResidual(EMT::PllInternalVariables::theta), {OMEGA_BASE + 0.5 * VQ + 0.5});
        success *= rowsEqual(pll.getResidual(EMT::PllInternalVariables::x), {0.25 * VQ});
        success *= pll.evaluateOutputs() == 0;
        success *= rowsEqual(pll.getOutput(EMT::PllOutputs::omega), {OMEGA_BASE + 0.5 * VQ + 0.5});
        success *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, PLL_TOL);

        return success.report(__func__);
      }

      /// An operator reads the frequency of a Pll, an output with Enzyme derivatives, through the signal that follows it
      TestOutcome frequencyReference()
      {
        TestStatus success = true;

        auto read = nlohmann::json::parse(CASE);
        read["buses"].push_back(nlohmann::json::parse(R"({"number": 2, "class": "Bus", "params": {"N": 1, "kv": 1.0}})"));
        read["devices"].push_back(nlohmann::json::parse(
            R"({"class": "VectorFit", "id": "Y1", "inputs": {"u": "PLL1.omega"}, "outputs": {"y": 2}, "params": {"D": [[0.5]]}})"));
        const auto system = makeSystem(read.dump().c_str());

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        setVariables(*system);
        constexpr RealT REL_TOL    = 1.0e-3;
        constexpr RealT VQ         = TWO<RealT> / std::numbers::sqrt3_v<RealT>;
        constexpr RealT OMEGA_BASE = TWO<RealT> * std::numbers::pi_v<RealT> * 60.0;

        // The frequency base raises the round-off of the difference, which passes at 1e-8 and not at 1e-9
        constexpr RealT PLL_TOL = 1.0e-8;

        // Four bus voltages, the two Pll variables and the signal of `omega`
        constexpr IdxT SIGNAL  = 6;
        success               *= system->size() == 7;

        // The signal starts at zero, so its residual is the frequency
        success *= system->evaluateResidual() == 0;
        success *= isEqual(system->getResidual().getData()[SIGNAL], OMEGA_BASE + 0.5 * VQ + 0.5);
        success *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, PLL_TOL);

        // The signal takes the tolerance of the frequency
        success *= system->setAbsoluteTolerance(REL_TOL) == 0;
        success *= isEqual(system->absoluteTolerance().getData()[SIGNAL], REL_TOL * OMEGA_BASE);

        return success.report(__func__);
      }

      /// Pll on a balanced bus of peak voltage 2 at the frequency base, with its angle on phase a
      TestOutcome sinusoidalState()
      {
        TestStatus success = true;

        constexpr RealT OMEGA_BASE = TWO<RealT> * std::numbers::pi_v<RealT> * 60.0;
        constexpr RealT SQRT3      = std::numbers::sqrt3_v<RealT>;

        // The angle advances at the frequency
        auto state                  = nlohmann::json::parse(R"({
          "frequency": 60.0,
          "buses": {"1": {"v": [[2.0, 0.0]]}},
          "devices": {"PLL1": {"theta": [0.0]}}
        })");
        state["buses"]["1"]["v"][1] = {-1.0, -SQRT3};
        state["buses"]["1"]["v"][2] = {-1.0, SQRT3};

        state["devices"]["PLL1"]["v"]      = state["buses"]["1"]["v"];
        state["devices"]["PLL1"]["omega"]  = {OMEGA_BASE};
        const auto system                  = makeSystem(CASE, state);
        state["devices"]["PLL1"]["omega"]  = {OMEGA_BASE + 1};
        success                           *= failsInitialization(CASE, state);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        auto& pll = system->device<PllT>("PLL1");

        // The state is the steady state of the case
        success *= rowsEqual(pll.yp(EMT::PllInternalVariables::theta), {OMEGA_BASE});
        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(system->bus("1").getResidual(EMT::BusInternalVariables::v), {0.0, 0.0, 0.0});
        success *= isEqual(pll.getResidual(EMT::PllInternalVariables::theta)[0], 0.0, std::numeric_limits<RealT>::epsilon() * OMEGA_BASE);
        success *= rowsEqual(pll.getResidual(EMT::PllInternalVariables::x), {0.0});
        success *= pll.evaluateOutputs() == 0;
        success *= rowsEqual(pll.getOutput(EMT::PllOutputs::omega), {OMEGA_BASE});

        return success.report(__func__);
      }

    private:
      /// Pll on a three-phase bus
      static constexpr const char* CASE = R"({
        "params": {"freq_base": 60.0, "va_base": 1.0e6},
        "buses": [{"number": 1, "class": "Bus", "params": {"N": 3, "kv": 1.0}}],
        "devices": [{"class": "Pll", "id": "PLL1", "inputs": {"v": 1}, "params": {"Kp": 0.5, "Ki": 0.25}}]
      })";

      static void setVariables(SystemT& system)
      {
        auto v                                 = system.bus("1").y(EMT::BusInternalVariables::v);
        v[1]                                   = 1.0;
        v[2]                                   = -1.0;
        auto& pll                              = system.device<PllT>("PLL1");
        pll.y(EMT::PllInternalVariables::x)[0] = 0.5;
      }
    };
  } // namespace Testing
} // namespace GridKit
