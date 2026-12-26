/**
 * @file PmuTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Residuals and steady state of the EMT phasor measurement unit.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <numbers>
#include <vector>

#include <nlohmann/json.hpp>

#include "SystemCases.hpp"

namespace GridKit
{
  namespace Testing
  {
    class PmuTests : private SystemCases
    {
      using LoadZT = EMT::LoadZ<RealT, IdxT>;
      using PmuT   = EMT::Pmu<RealT, IdxT>;

    public:
      /// Pmu on a three-phase bus at (0, 1, -1) with the currents (3, 0, -3) of a load: squared voltages 2, active power 3
      /// and reactive power 3 sqrt(3)
      TestOutcome residual()
      {
        TestStatus success = true;

        const auto system = makeSystem(CASE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        auto v     = system->bus("1").y(EMT::BusInternalVariables::v);
        v[1]       = 1.0;
        v[2]       = -1.0;
        auto& load = system->device<LoadZT>("LD1");
        auto  i    = load.y(EMT::LoadZInternalVariables::i);
        i[0]       = 3.0;
        i[2]       = -3.0;

        auto& pmu                                  = system->device<PmuT>("PMU1");
        pmu.y(EMT::PmuInternalVariables::vms)[0]   = 4.0;
        pmu.y(EMT::PmuInternalVariables::theta)[0] = 0.25;
        pmu.y(EMT::PmuInternalVariables::x)[0]     = 0.5;
        pmu.y(EMT::PmuInternalVariables::vrms)[0]  = 0.5;
        pmu.y(EMT::PmuInternalVariables::omega)[0] = 0.25;

        constexpr RealT REL_TOL = 1.0e-3;
        const RealT     VQ      = TWO<RealT> / std::numbers::sqrt3_v<RealT> * std::cos(0.25);

        // The frequency base raises the round-off of the difference, which passes at 1e-8 and not at 1e-9
        constexpr RealT PMU_TOL = 1.0e-8;

        // Three bus voltages, seven Pmu variables and three load currents
        success *= system->size() == 13;
        success *= system->tagDifferentiable() == 0;
        success *= system->tag() == std::vector<bool>{false, false, false, true, true, true, true, true, false, false, false, false, false};

        // Each mean moves toward its instantaneous value over half a cycle of the frequency base, and the bus has only the load current
        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(system->bus("1").getResidual(EMT::BusInternalVariables::v), {3.0, 0.0, -3.0});
        success *= rowsEqual(pmu.getResidual(EMT::PmuInternalVariables::vms), {-240.0});
        success *= rowsEqual(pmu.getResidual(EMT::PmuInternalVariables::p), {360.0});
        success *= rowsEqual(pmu.getResidual(EMT::PmuInternalVariables::q), {360.0 * std::numbers::sqrt3_v<RealT>});
        success *= rowsEqual(pmu.getResidual(EMT::PmuInternalVariables::theta), {0.25});
        success *= rowsEqual(pmu.getResidual(EMT::PmuInternalVariables::x), {0.25 * VQ});
        success *= rowsEqual(pmu.getResidual(EMT::PmuInternalVariables::vrms), {1.5});
        success *= rowsEqual(pmu.getResidual(EMT::PmuInternalVariables::omega), {OMEGA_BASE + 0.5 * VQ + 0.25});
        success *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, PMU_TOL);

        // The tolerances follow the base voltage of the bus, 2 kV, the system power base, 1 MVA, and the frequency base
        success *= system->setAbsoluteTolerance(REL_TOL) == 0;
        success *= rowsEqual(pmu.absoluteTolerance(EMT::PmuInternalVariables::vms), {4.0});
        success *= rowsEqual(pmu.absoluteTolerance(EMT::PmuInternalVariables::p), {1000.0});
        success *= rowsEqual(pmu.absoluteTolerance(EMT::PmuInternalVariables::q), {1000.0});
        success *= rowsEqual(pmu.absoluteTolerance(EMT::PmuInternalVariables::theta), {REL_TOL});
        success *= rowsEqual(pmu.absoluteTolerance(EMT::PmuInternalVariables::x), {REL_TOL * OMEGA_BASE});
        success *= rowsEqual(pmu.absoluteTolerance(EMT::PmuInternalVariables::vrms), {2.0});
        success *= rowsEqual(pmu.absoluteTolerance(EMT::PmuInternalVariables::omega), {REL_TOL * OMEGA_BASE});

        return success.report(__func__);
      }

      /// A dead bus has no RMS voltage, and its square root has a finite derivative
      TestOutcome deadBus()
      {
        TestStatus success = true;

        auto open = nlohmann::json::parse(CASE);
        open["devices"].erase(1);
        open["devices"][0]["ports"].erase("i");
        auto state                        = nlohmann::json::parse(R"({
          "buses": {"1": {"v": [0.0, 0.0, 0.0]}},
          "devices": {"PMU1": {"i": [0.0, 0.0, 0.0], "vrms": [0.0], "theta": [0.25], "p": [0.0], "q": [0.0]}}
        })");
        state["devices"]["PMU1"]["omega"] = {OMEGA_BASE};
        const auto system                 = makeSystem(open.dump().c_str(), state);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        auto& pmu  = system->device<PmuT>("PMU1");
        success   *= system->evaluateResidual() == 0;
        success   *= atRest<EMT::PmuInternalVariables>(pmu);

        success              *= system->evaluateJacobian() == 0;
        const RealT* entries  = system->getCsrJacobian()->getValues();
        success              *= std::all_of(entries, entries + system->nnz(), [](RealT entry)
                               { return std::isfinite(entry); });

        return success.report(__func__);
      }

      /// Pmu on a three-phase bus between a source of 2 V RMS at pi/4 behind a unit conductance and a load of impedance
      /// 1 + 2j at the frequency base, which draws the peak current 1 at angle zero
      TestOutcome sinusoidalState()
      {
        TestStatus success = true;

        const auto balanced_case = sourceCase();
        const auto state         = sourceState();
        const auto system        = makeSystem(balanced_case.dump().c_str(), state);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        // The means rest at 1.1e-13 from the rounding of the sums over the phases
        constexpr RealT REST_TOL = 2.0e-13;

        // The state is the steady state of the case at time zero, and the angle advances at the frequency
        auto& pmu  = system->device<PmuT>("PMU1");
        success   *= rowsEqual(pmu.yp(EMT::PmuInternalVariables::theta), {OMEGA_BASE});
        success   *= system->evaluateResidual() == 0;
        success   *= atRest<EMT::PmuInternalVariables>(pmu, REST_TOL);

        // The Pmu tracks the voltage, and the square root of the mean square is nonnegative
        auto invalid                         = state;
        invalid["devices"]["PMU1"]["omega"]  = {OMEGA_BASE + 1};
        success                             *= failsInitialization(balanced_case.dump().c_str(), invalid);
        invalid                              = state;
        invalid["devices"]["PMU1"]["theta"]  = {0.0};
        success                             *= failsInitialization(balanced_case.dump().c_str(), invalid);
        invalid                              = state;
        invalid["devices"]["PMU1"]["vrms"]   = {-std::sqrt(7.5)};
        success                             *= failsInitialization(balanced_case.dump().c_str(), invalid);

        return success.report(__func__);
      }

      /// The powers of an unbalanced or a constant current oscillate, so their values at time zero are not a steady state
      TestOutcome oscillatingPowers()
      {
        TestStatus success = true;

        // Phase a of the load draws twice the current from twice the conductance
        auto unbalanced                                    = sourceCase();
        unbalanced["devices"][0]["params"]["Y"]["D"][0][0] = 2.0;
        unbalanced["devices"][1]["params"]["Z"]["D"][0][0] = 0.5;
        unbalanced["devices"][1]["params"]["Z"]["E"][0][0] = ONE<RealT> / OMEGA_BASE;

        auto state                        = sourceState();
        state["devices"]["VS1"]["i"][0]   = {2.0, 0.0};
        state["devices"]["LD1"]["i"][0]   = {-2.0, 0.0};
        state["devices"]["PMU1"]["i"][0]  = {-2.0, 0.0};
        state["devices"]["PMU1"]["p"]     = {-2.5};
        state["devices"]["PMU1"]["q"]     = {-5.0};
        success                          *= failsInitialization(unbalanced.dump().c_str(), state);

        // An open input is constant
        auto open = sourceCase();
        open["devices"][2]["ports"].erase("i");
        state                          = sourceState();
        state["devices"]["PMU1"]["i"]  = {1.0, 0.0, 0.0};
        state["devices"]["PMU1"]["p"]  = {1.0};
        state["devices"]["PMU1"]["q"]  = {2.0};
        success                       *= failsInitialization(open.dump().c_str(), state);

        // Without a current the powers are zero
        state["devices"]["PMU1"]["i"]  = {0.0, 0.0, 0.0};
        state["devices"]["PMU1"]["p"]  = {0.0};
        state["devices"]["PMU1"]["q"]  = {0.0};
        success                       *= makeSystem(open.dump().c_str(), state) != nullptr;

        return success.report(__func__);
      }

    private:
      static constexpr RealT OMEGA_BASE = TWO<RealT> * std::numbers::pi_v<RealT> * 60.0;

      /// Pmu on a three-phase bus of base voltage 2 kV, which reads the current of a load
      static constexpr const char* CASE = R"({
        "params": {"freq_base": 60.0, "va_base": 1.0e6},
        "buses": [{"number": 1, "class": "Bus", "params": {"N": 3, "kv": 2.0}}],
        "devices": [{"class": "Pmu", "id": "PMU1", "ports": {"bus": 1, "i": 8}, "params": {"Kp": 0.5, "Ki": 0.25}},
                    {"class": "LoadZ", "id": "LD1", "ports": {"bus": 1, "i": 8},
                     "params": {"N": 3, "Z": {"D": [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]}}}]
      })";

      /// Source, load and Pmu of `sinusoidalState`
      static nlohmann::json sourceCase()
      {
        constexpr RealT SHIFT = TWO<RealT> * std::numbers::pi_v<RealT> / THREE<RealT>;
        constexpr RealT PHI   = std::numbers::pi_v<RealT> / FOUR<RealT>;
        constexpr RealT L     = TWO<RealT> / OMEGA_BASE;

        auto result                              = nlohmann::json::parse(R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 3, "kv": 2.0}}],
          "devices": [{"class": "VoltageSource", "id": "VS1", "ports": {"bus": 1},
                       "params": {"N": 3, "E": [2.0, 2.0, 2.0], "Y": {"D": [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]}}},
                      {"class": "LoadZ", "id": "LD1", "ports": {"bus": 1, "i": 8},
                       "params": {"N": 3, "Z": {"D": [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]}}},
                      {"class": "Pmu", "id": "PMU1", "ports": {"bus": 1, "i": 8}, "params": {"Kp": 0.5, "Ki": 0.25}}]
        })");
        result["devices"][0]["params"]["phi"]    = {PHI, PHI - SHIFT, PHI + SHIFT};
        result["devices"][0]["params"]["omega"]  = OMEGA_BASE;
        result["devices"][1]["params"]["Z"]["E"] = {{L, 0.0, 0.0}, {0.0, L, 0.0}, {0.0, 0.0, L}};
        return result;
      }

      /// Bus voltage 1 + 2j, source current 1 and load current -1 in phase a. The load current flows into the bus, so the
      /// powers are negative
      static nlohmann::json sourceState()
      {
        auto result                        = nlohmann::json::parse(R"({"frequency": 60.0, "devices": {"PMU1": {"p": [-1.5], "q": [-3.0]}}})");
        result["buses"]["1"]["v"]          = balanced(1.0, 2.0);
        result["devices"]["VS1"]["i"]      = balanced(1.0, 0.0);
        result["devices"]["LD1"]["i"]      = balanced(-1.0, 0.0);
        result["devices"]["PMU1"]["i"]     = balanced(-1.0, 0.0);
        result["devices"]["PMU1"]["vrms"]  = {std::sqrt(7.5)};
        result["devices"]["PMU1"]["theta"] = {std::atan2(2.0, 1.0)};
        result["devices"]["PMU1"]["omega"] = {OMEGA_BASE};
        return result;
      }
    };
  } // namespace Testing
} // namespace GridKit
