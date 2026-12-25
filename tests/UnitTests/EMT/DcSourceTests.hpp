/**
 * @file DcSourceTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Residuals and initial states of the EMT battery and photovoltaic array.
 */

#pragma once

#include <nlohmann/json.hpp>

#include "SystemCases.hpp"

namespace GridKit
{
  namespace Testing
  {
    class DcSourceTests : private SystemCases
    {
      /// A battery and an array between two rails, with a load on each rail
      static constexpr const char* CASE = R"({
        "params": {"freq_base": 60.0, "va_base": 2.0},
        "buses": [{"number": 1, "class": "Bus", "params": {"N": 1, "kv": 0.001}},
                  {"number": 2, "class": "Bus", "params": {"N": 1, "kv": 0.001}}],
        "devices": [{"class": "Battery", "id": "B1", "ports": {"vpos": 1, "vneg": 2}, "params": {"E": 4.0, "R": 0.5}},
                    {"class": "PvArray", "id": "PV1", "ports": {"vpos": 1, "vneg": 2},
                     "params": {"V": [0.0, 2.0, 4.0, 6.0, 8.0], "I": [4.0, 3.5, 2.5, 1.5, 0.0]}},
                    {"class": "LoadZ", "id": "POS", "ports": {"bus": 1}, "params": {"N": 1, "Z": {"D": [[0.5]]}}},
                    {"class": "LoadZ", "id": "NEG", "ports": {"bus": 2}, "params": {"N": 1, "Z": {"D": [[0.5]]}}}]
      })";

      static constexpr RealT JACOBIAN_TOL = 1.0e-10;

    public:
      /// An array halfway between two points of its curve, at half its irradiance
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

        auto& battery = system->device<EMT::Battery<RealT, IdxT>>("B1");
        auto& array   = system->device<EMT::PvArray<RealT, IdxT>>("PV1");

        system->bus("1").y(EMT::BusInternalVariables::v)[0]           = 2.0;
        system->bus("2").y(EMT::BusInternalVariables::v)[0]           = -1.0;
        battery.y(EMT::BatteryInternalVariables::i)[0]                = 1.0;
        array.y(EMT::PvArrayInternalVariables::i)[0]                  = 0.5;
        system->input(array, EMT::PvArraySignalInputs::irradiance)[0] = 0.5;

        // The array gives 3 at 3 V, halfway between its second and third points
        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(battery.getResidual(EMT::BatteryInternalVariables::i), {0.5});
        success *= rowsEqual(array.getResidual(EMT::PvArrayInternalVariables::i), {1.0}, kTol);
        success *= rowsEqual(system->bus("1").getResidual(EMT::BusInternalVariables::v), {1.5});
        success *= rowsEqual(system->bus("2").getResidual(EMT::BusInternalVariables::v), {-1.5});
        success *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, JACOBIAN_TOL);

        success *= system->setAbsoluteTolerance(REL_TOL) == 0;
        success *= rowsEqual(battery.absoluteTolerance(EMT::BatteryInternalVariables::i), {0.5 * REL_TOL});
        success *= rowsEqual(array.absoluteTolerance(EMT::PvArrayInternalVariables::i), {4.0 * REL_TOL});

        return success.report(__func__);
      }

      /// The two sources share the loads of the rails
      TestOutcome initialState()
      {
        TestStatus success = true;

        auto data                          = nlohmann::json::parse(CASE);
        data["devices"][0]["params"]["E"]  = 3.75;
        auto state                         = nlohmann::json::parse(R"({
          "buses": {"1": {"v": [1.5]}, "2": {"v": [-1.5]}},
          "devices": {"B1": {"i": [1.5]}, "PV1": {"irradiance": [0.5], "i": [1.5]}, "POS": {"i": [-3.0]}, "NEG": {"i": [3.0]}}
        })");
        success                           *= makeSystem(data.dump().c_str(), state) != nullptr;

        // The current is that of the curve at the irradiance
        state["devices"]["PV1"]["irradiance"]  = {1.0};
        success                               *= failsInitialization(data.dump().c_str(), state);

        return success.report(__func__);
      }

      /// A battery without resistance and an array whose curve does not fall to zero fail verification
      TestOutcome invalidData()
      {
        TestStatus success = true;

        const auto with = [](size_t device, const char* parameter, const nlohmann::json& value)
        {
          auto data                                    = nlohmann::json::parse(CASE);
          data["devices"][device]["params"][parameter] = value;
          return data.dump();
        };

        success *= makeSystem(with(0, "R", 0.0).c_str()) == nullptr;
        success *= makeSystem(with(1, "V", {0.0, 2.0, 1.0, 6.0, 8.0}).c_str()) == nullptr;
        success *= makeSystem(with(1, "I", {4.0, 3.5, 2.5, 1.5, 1.0}).c_str()) == nullptr;
        success *= rejected(with(1, "V", {0.0, 2.0, 4.0, 6.0}).c_str());

        return success.report(__func__);
      }
    };
  } // namespace Testing
} // namespace GridKit
