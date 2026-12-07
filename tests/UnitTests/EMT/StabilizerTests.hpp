/**
 * @file StabilizerTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Residuals and Jacobian of the EMT power system stabilizer.
 */

#pragma once

#include <utility>

#include <nlohmann/json.hpp>

#include <GridKit/CommonMath.hpp>

#include "SystemCases.hpp"

namespace GridKit
{
  namespace Testing
  {
    class StabilizerTests : private SystemCases
    {
    public:
      /// A second-order notch filter 1 + 0.5 s + 0.25 s^2 with input 0.5, two lead-lags, a washout and limits of 0.125
      TestOutcome ieeest()
      {
        TestStatus success = true;

        constexpr const char* CASE = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [],
          "devices": [{"class": "Ieeest", "id": "PSS",
                       "params": {"A1": 0.5, "A2": 0.25, "A5": 1.0, "A6": 0.5, "T1": 1.0, "T2": 2.0, "T3": 1.0, "T4": 2.0,
                                  "T5": 2.0, "T6": 4.0, "Ks": 2.0, "Lsmin": -0.125, "Lsmax": 0.125}}]
        })";

        constexpr const char* STATE = R"({"devices": {"PSS": {
          "x1": [0.25], "x2": [0.125], "x5": [0.25], "x6": [0.125], "x7": [0.0625], "v4": [0.5], "v5": [0.3125],
          "v6": [0.25], "v7": [0.0625], "vss": [0.03125], "u": [0.5]}}})";

        const auto system = makeSystem(CASE, STATE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        using Variables = EMT::IeeestInternalVariables;

        auto& stabilizer = system->device("PSS");

        success *= system->tagDifferentiable() == 0;
        success *= stabilizer.tag() == controllerTags({Variables::x1, Variables::x2, Variables::x3, Variables::x4, Variables::x5, Variables::x6, Variables::x7});

        for (const auto& [time_constant, variable] : {std::pair{"T2", Variables::x5}, std::pair{"T4", Variables::x6}, std::pair{"T6", Variables::x7}})
        {
          auto data                                    = nlohmann::json::parse(CASE);
          data["devices"][0]["params"][time_constant]  = 0.0;
          const auto bypass                            = makeSystem(data.dump().c_str(), STATE);
          auto       expected                          = stabilizer.tag();
          expected[static_cast<IdxT>(variable)]        = false;
          success                                     *= bypass && bypass->tagDifferentiable() == 0 && bypass->device("PSS").tag() == expected;
        }

        // The second derivative of the filtered signal is (0.5 - 0.25 - 0.5 * 0.125) / 0.25
        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(stabilizer.getResidual(Variables::x1), {0.125});
        success *= rowsEqual(stabilizer.getResidual(Variables::x2), {0.75});
        success *= rowsEqual(stabilizer.getResidual(Variables::x3), {0.0});
        success *= rowsEqual(stabilizer.getResidual(Variables::x4), {0.0});
        success *= rowsEqual(stabilizer.getResidual(Variables::x5), {0.25});
        success *= rowsEqual(stabilizer.getResidual(Variables::x6), {0.1875});
        success *= rowsEqual(stabilizer.getResidual(Variables::x7), {0.1875});
        success *= rowsEqual(stabilizer.getResidual(Variables::v4), {0.25});
        success *= rowsEqual(stabilizer.getResidual(Variables::v5), {0.125});
        success *= rowsEqual(stabilizer.getResidual(Variables::v6), {-0.0625});
        success *= rowsEqual(stabilizer.getResidual(Variables::v7), {0.5});
        success *= rowsEqual(stabilizer.getResidual(Variables::vss), {-0.03125 + Math::clamp(0.0625, -0.125, 0.125)});
        success *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, kTol);

        // A constant input passes the filter and the lead-lags, and the washout removes it
        const auto rest  = makeSystem(CASE, R"({"devices": {"PSS": {
          "x1": [0.5], "x5": [0.5], "x6": [0.5], "x7": [0.5], "v4": [0.5], "v5": [0.5], "v6": [0.5], "u": [0.5]}}})");
        success         *= rest != nullptr && rest->evaluateResidual() == 0;
        if (success)
        {
          success *= atRest<Variables>(rest->device("PSS"));
        }

        auto invalid                               = nlohmann::json::parse(CASE);
        invalid["devices"][0]["params"]["Tdelay"]  = 0.125;
        success                                   *= makeSystem(invalid.dump().c_str(), "{}") == nullptr;

        return success.report(__func__);
      }
    };
  } // namespace Testing
} // namespace GridKit
