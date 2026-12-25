/**
 * @file BridgeTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Residuals and steady state of the EMT three-phase bridge converter.
 */

#pragma once

#include <array>
#include <string>

#include <nlohmann/json.hpp>

#include "SystemCases.hpp"

namespace GridKit
{
  namespace Testing
  {
    class BridgeTests : private SystemCases
    {
      using BridgeT   = EMT::Bridge<RealT, IdxT>;
      using Variables = EMT::BridgeInternalVariables;
      using Inputs    = EMT::BridgeSignalInputs;

      /// Two converters whose carrier is faster than the smoothing, so the poles follow the duty ratios
      static constexpr const char* CASE = R"({
        "params": {"freq_base": 60.0, "va_base": 2.0},
        "buses": [{"number": 1, "class": "Bus", "params": {"N": 3, "kv": 0.001}},
                  {"number": 2, "class": "Bus", "params": {"N": 1, "kv": 0.001}},
                  {"number": 3, "class": "Bus", "params": {"N": 1, "kv": 0.001}}],
        "devices": [{"class": "Bridge", "id": "C1", "ports": {"bus": 1, "vpos": 2, "vneg": 3},
                     "params": {"Np": 2, "Rs": 0.5, "Ls": 0.25, "C": 0.5, "G": 0.25, "Rd": 0.5, "Rg": 0.5, "Lg": 0.5,
                                "pwm": {"fc": 1000.0, "mu": 240.0, "injection": false}}}]
      })";

    public:
      /// Two converters away from rest, for each series of the modulation
      TestOutcome residual()
      {
        TestStatus success = true;

        constexpr RealT REL_TOL = 1.0e-3;

        // Each series of the modulation, by the carrier frequency
        for (const RealT fc : {1000.0, 100.0, 16.0})
        {
          auto data                                  = nlohmann::json::parse(CASE);
          data["devices"][0]["params"]["pwm"]["fc"]  = fc;
          const auto system                          = makeSystem(data.dump().c_str());
          success                                   *= system != nullptr;
          if (!success)
          {
            return success.report(__func__);
          }
          setVariables(*system);
          success *= jacobianMatchesResidual(*system, 0.0078125, ALPHA, kTol);
        }

        const auto system = makeSystem(CASE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        setVariables(*system);
        auto& converter = system->device<BridgeT>("C1");

        success *= system->tagDifferentiable() == 0;
        success *= converter.tag() == std::vector<bool>{true, true, true, true, true, true, true, true, true, false, false, false, false, false, false, false};
        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(converter.getResidual(Variables::i), {-0.25, 0.625, 0.625});
        success *= rowsEqual(converter.getResidual(Variables::vo), {0.375, -0.1875, -0.1875});
        success *= rowsEqual(converter.getResidual(Variables::ig), {-0.5, 0.25, 0.25});
        success *= rowsEqual(converter.getResidual(Variables::s), {0.0, -0.125, -0.125});
        success *= rowsEqual(converter.getResidual(Variables::idq), {1.0, 0.0});
        success *= rowsEqual(converter.getResidual(Variables::vodq), {0.5, 0.0});

        // Both converters feed the bus, and each has its own DC link
        success *= rowsEqual(system->bus("1").getResidual(EMT::BusInternalVariables::v), {1.0, -0.5, -0.5});
        success *= rowsEqual(system->bus("2").getResidual(EMT::BusInternalVariables::v), {-0.25});
        success *= rowsEqual(system->bus("3").getResidual(EMT::BusInternalVariables::v), {0.25});

        success *= system->setAbsoluteTolerance(REL_TOL) == 0;
        success *= rowsEqual(converter.absoluteTolerance(Variables::i), {2.0 * REL_TOL, 2.0 * REL_TOL, 2.0 * REL_TOL});
        success *= rowsEqual(converter.absoluteTolerance(Variables::vo), {REL_TOL, REL_TOL, REL_TOL});
        success *= rowsEqual(converter.absoluteTolerance(Variables::ig), {2.0 * REL_TOL, 2.0 * REL_TOL, 2.0 * REL_TOL});
        success *= rowsEqual(converter.absoluteTolerance(Variables::s), {REL_TOL, REL_TOL, REL_TOL});
        success *= rowsEqual(converter.absoluteTolerance(Variables::idq), {2.0 * REL_TOL, 2.0 * REL_TOL});
        success *= rowsEqual(converter.absoluteTolerance(Variables::vodq), {REL_TOL, REL_TOL});

        return success.report(__func__);
      }

      /// Open bus, with the filter capacitors at twice the voltage of the poles
      TestOutcome sinusoidalState()
      {
        TestStatus success = true;

        auto  data      = nlohmann::json::parse(CASE);
        auto& converter = data["devices"][0];
        converter["params"].update({{"Rs", 0.0}, {"Ls", 0.125}, {"C", 0.25}, {"G", 0.0}, {"Rd", 0.0}});
        for (const int bus : {2, 3})
        {
          data["devices"].push_back({{"class", "LoadRLC"}, {"id", "DC" + std::to_string(bus)}, {"ports", {{"bus", bus}}}, {"params", {{"N", 1}, {"C", {1.0}}}}});
        }
        auto state                   = nlohmann::json::parse(R"({
          "buses": {"2": {"v": [2.0]}, "3": {"v": [-2.0]}},
          "devices": {"C1": {"theta": [0.0], "mdq": [0.5, 0.0], "ig": [0.0, 0.0, 0.0], "idq": [0.0, 2.0], "vodq": [2.0, 0.0]},
                      "DC2": {"i": [0.0]}, "DC3": {"i": [0.0]}}
        })");
        state["frequency"]           = FREQUENCY;
        state["buses"]["1"]["v"]     = balanced(2.0, 0.0);
        state["devices"]["C1"]["vo"] = balanced(2.0, 0.0);
        state["devices"]["C1"]["i"]  = balanced(0.0, 2.0);

        const auto system = makeSystem(data.dump().c_str(), state);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        success *= system->evaluateResidual() == 0;
        success *= atRest<Variables>(system->device<BridgeT>("C1"), SINUSOID_TOL);
        success *= isEqual(system->device("C1").yp(Variables::i)[0], -8.0, SINUSOID_TOL);

        state["devices"]["C1"]["idq"]  = {0.0, 1.0};
        success                       *= failsInitialization(data.dump().c_str(), state);

        return success.report(__func__);
      }

      /// A bridge without converters, a capacitor or a carrier, or with a negative resistance, fails verification
      TestOutcome invalidData()
      {
        TestStatus success = true;

        const auto invalid = [](const char* parameter, const nlohmann::json& value)
        {
          auto data                               = nlohmann::json::parse(CASE);
          data["devices"][0]["params"][parameter] = value;
          return makeSystem(data.dump().c_str()) == nullptr;
        };

        success *= invalid("Np", 0);
        success *= invalid("C", 0.0);
        success *= invalid("Rd", -1.0);
        success *= invalid("pwm", {{"fc", 0.0}});

        return success.report(__func__);
      }

    private:
      static void setVariables(SystemT& system)
      {
        auto& converter = system.device<BridgeT>("C1");
        std::ranges::copy(std::array{1.0, -0.5, -0.5}, system.bus("1").y(EMT::BusInternalVariables::v).begin());
        system.bus("2").y(EMT::BusInternalVariables::v)[0] = 2.0;
        system.bus("3").y(EMT::BusInternalVariables::v)[0] = -2.0;
        std::ranges::copy(std::array{1.0, -0.5, -0.5}, converter.y(Variables::i).begin());
        std::ranges::copy(std::array{0.5, -0.25, -0.25}, converter.y(Variables::vo).begin());
        std::ranges::copy(std::array{0.5, -0.25, -0.25}, converter.y(Variables::ig).begin());
        std::ranges::copy(std::array{0.75, 0.5, 0.5}, converter.y(Variables::s).begin());
        system.input(converter, Inputs::mdq)[0] = 0.5;
      }
    };
  } // namespace Testing
} // namespace GridKit
