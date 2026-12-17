/**
 * @file RegcaTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Residuals and steady state of the EMT renewable energy generator/converter.
 */

#pragma once

#include <cmath>
#include <numbers>
#include <vector>

#include <nlohmann/json.hpp>

#include "SystemCases.hpp"

namespace GridKit
{
  namespace Testing
  {
    class RegcaTests : private SystemCases
    {
      using RegcaT = EMT::Regca<RealT, IdxT>;

    public:
      /// Regca at a terminal voltage of 0.75 and angle zero, with orders of 0.5 that its ceiling and its rate limit reduce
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
        using Variables = EMT::RegcaInternalVariables;

        constexpr RealT REL_TOL = 1.0e-3;

        // Peak phase current of one per unit, and the reactive current on phases b and c at angle zero
        const RealT peak       = std::sqrt(TWO<RealT> / THREE<RealT>);
        const RealT quadrature = HALF<RealT> * std::numbers::sqrt3_v<RealT> * 0.125;

        auto& converter = system->device<RegcaT>("GEN");

        // The rating is 2 on the system base, so the ceiling falls toward 0.5 and lets 0.375 of the active order
        // through. The reactive current would rise at 0.75 and is limited to its rate of 0.25.
        success *= system->size() == 13;
        success *= system->tagDifferentiable() == 0;
        success *= converter.tag() == std::vector<bool>{true, true, true, false, false, false};
        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(converter.getResidual(Variables::il), {-0.5});
        success *= rowsEqual(converter.getResidual(Variables::ip), {0.25});
        success *= rowsEqual(converter.getResidual(Variables::iq), {0.25});
        success *= rowsEqual(converter.getResidual(Variables::i),
                             {-0.5 + peak * 0.25, 0.25 + peak * (-0.125 - quadrature), 0.25 + peak * (-0.125 + quadrature)});
        success *= rowsEqual(system->bus("1").getResidual(EMT::BusInternalVariables::v), {0.5, -0.25, -0.25});
        success *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, kTol);

        // The per-unit currents take the relative tolerance, and the currents into the bus that of the system power
        // base at the base voltage of the bus
        success *= system->setAbsoluteTolerance(REL_TOL) == 0;
        success *= rowsEqual(converter.absoluteTolerance(Variables::il), {REL_TOL});
        success *= rowsEqual(converter.absoluteTolerance(Variables::ip), {REL_TOL});
        success *= rowsEqual(converter.absoluteTolerance(Variables::iq), {REL_TOL});
        success *= rowsEqual(converter.absoluteTolerance(Variables::i), {REL_TOL, REL_TOL, REL_TOL});

        // A rate limit of zero is none
        auto unlimited_case                              = nlohmann::json::parse(CASE);
        unlimited_case["devices"][0]["params"]["Rqmax"]  = 0.0;
        const auto unlimited                             = makeSystem(unlimited_case.dump().c_str());
        success                                         *= unlimited != nullptr;
        if (success)
        {
          setVariables(*unlimited);
          success *= unlimited->evaluateResidual() == 0;
          success *= rowsEqual(unlimited->device<RegcaT>("GEN").getResidual(Variables::iq), {0.75});
        }

        auto invalid                              = nlohmann::json::parse(CASE);
        invalid["devices"][0]["params"]["Rqmin"]  = 1.0;
        success                                  *= makeSystem(invalid.dump().c_str()) == nullptr;

        return success.report(__func__);
      }

      /// Regca at a terminal voltage of 0.75 with its ceiling at rest, feeding a resistor from its limited active current
      TestOutcome sinusoidalState()
      {
        TestStatus success = true;

        const RealT PEAK = std::sqrt(TWO<RealT> / THREE<RealT>);

        // The resistor takes the active current 0.25 at the bus voltage, and the angle of the Pll advances at the frequency
        auto data                             = nlohmann::json::parse(CASE);
        data["devices"][0]["inputs"]["theta"] = "PLL1.theta";
        data["devices"].push_back(nlohmann::json::parse(
            R"({"class": "LoadRLC", "id": "LD1", "buses": {"bus": 1}, "params": {"N": 3, "R": [3000.0, 3000.0, 3000.0]}})"));
        data["devices"].push_back(nlohmann::json::parse(
            R"({"class": "Pll", "id": "PLL1", "inputs": {"v": 1}, "params": {"Kp": 0.5, "Ki": 0.25}})"));
        auto state                   = nlohmann::json::parse(R"({
          "frequency": 60.0,
          "devices": {"GEN": {"theta": [0.0], "iqcmd": [0.0], "vt": [750.0], "ipcmd": [0.5]},
                      "PLL1": {"theta": [0.0], "omega": [376.99111843077515]}}
        })");
        state["buses"]["1"]["v"]     = balanced(750.0 * PEAK, 0.0);
        state["devices"]["GEN"]["i"] = balanced(0.25 * PEAK, 0.0);

        state["devices"]["PLL1"]["v"] = state["buses"]["1"]["v"];
        state["devices"]["LD1"]["i"]  = balanced(-0.25 * PEAK, 0.0);
        const auto system             = makeSystem(data.dump().c_str(), state);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        using Variables = EMT::RegcaInternalVariables;

        auto& converter = system->device<RegcaT>("GEN");

        // The state is the steady state of the case
        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(system->bus("1").getResidual(EMT::BusInternalVariables::v), {0.0, 0.0, 0.0}, SINUSOID_TOL);
        success *= rowsEqual(converter.getResidual(Variables::il), {0.0}, SINUSOID_TOL);
        success *= rowsEqual(converter.getResidual(Variables::ip), {0.0}, SINUSOID_TOL);
        success *= rowsEqual(converter.getResidual(Variables::iq), {0.0}, SINUSOID_TOL);
        success *= rowsEqual(converter.getResidual(Variables::i), {0.0, 0.0, 0.0}, SINUSOID_TOL);

        return success.report(__func__);
      }

    private:
      static void setVariables(SystemT& system)
      {
        auto& converter               = system.device<RegcaT>("GEN");
        using Variables               = EMT::RegcaInternalVariables;
        converter.y(Variables::il)[0] = 0.75;
        converter.y(Variables::ip)[0] = 0.25;
        converter.y(Variables::iq)[0] = 0.125;
        auto i                        = converter.y(Variables::i);
        i[0]                          = 0.5;
        i[1] = i[2]                                         = -0.25;
        system.input(converter, EMT::RegcaInputs::vt)[0]    = 750.0;
        system.input(converter, EMT::RegcaInputs::ipcmd)[0] = 0.5;
        system.input(converter, EMT::RegcaInputs::iqcmd)[0] = 0.5;
      }

      /// Regca of rating 2 on the system base, on a three-phase bus
      static constexpr const char* CASE = R"({
        "params": {"freq_base": 60.0, "va_base": 1.0e3},
        "buses": [{"number": 1, "class": "Bus", "params": {"N": 3, "kv": 1.0}}],
        "devices": [{"class": "Regca", "id": "GEN", "buses": {"bus": 1},
                     "params": {"V": 1000.0, "mva": 0.002, "Tg": 0.5, "TM": 0.5, "Rqmax": 0.125, "Rqmin": -0.125,
                                "Rpmax": 5.0, "IL1": 0.5, "VL0": 0.5, "VL1": 1.0, "VA0": 0.25, "VA1": 1.25,
                                "Vhvmax": 1.25, "Khv": 1.0, "Qmin": -0.5}}]
      })";
    };
  } // namespace Testing
} // namespace GridKit
