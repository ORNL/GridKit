/**
 * @file ExciterTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Residuals and Jacobians of EMT exciters.
 */

#pragma once

#include <nlohmann/json.hpp>

#include <GridKit/CommonMath.hpp>

#include "SystemCases.hpp"

namespace GridKit
{
  namespace Testing
  {
    class ExciterTests : private SystemCases
    {
    public:
      /// A terminal voltage of 1.25 against a reference of 1.5 and three added signals leaves a voltage error residual of 0.203125
      TestOutcome sexsPti()
      {
        TestStatus success = true;

        constexpr const char* CASE = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [],
          "devices": [{"class": "SexsPti", "id": "EX",
                       "params": {"V": 2.0, "K": 8.0, "Ta": 1.0, "Tb": 2.0, "Te": 0.5, "Efdmin": -4.0, "Efdmax": 4.0}}]
        })";

        constexpr const char* STATE = R"({"devices": {"EX": {
          "vr": [0.25], "efd": [1.0], "vtr": [0.125],
          "vt": [2.5], "vref": [1.5], "vs": [0.0625], "vuel": [0.03125], "voel": [-0.015625]}}})";

        const auto system = makeSystem(CASE, STATE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        using Variables = EMT::SexsPtiInternalVariables;

        auto& exciter = system->device("EX");

        success *= system->tagDifferentiable() == 0;
        success *= exciter.tag() == controllerTags({Variables::vr, Variables::efd});
        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(exciter.getResidual(Variables::vr), {-0.1875});
        success *= rowsEqual(exciter.getResidual(Variables::efd), {Math::antiwindup(1.0, -3.0, -4.0, 4.0)});
        success *= rowsEqual(exciter.getResidual(Variables::vtr), {0.203125});
        success *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, kTol);

        // A voltage error of 0.125 rests at a field voltage of the gain times the error
        const auto rest = makeSystem(
            CASE, R"({"devices": {"EX": {"vr": [-0.125], "efd": [1.0], "vtr": [0.125], "vt": [2.5], "vref": [1.375]}}})");
        success *= rest != nullptr && rest->evaluateResidual() == 0;
        if (success)
        {
          success *= atRest<Variables>(rest->device("EX"));
        }

        auto invalid = nlohmann::json::parse(CASE);
        invalid["devices"][0]["params"].erase("Tb");
        success *= makeSystem(invalid.dump().c_str(), "{}") == nullptr;

        return success.report(__func__);
      }

      /// Saturation points (1, 0) and (2, 0.5) begin the saturation at 1 with unit gain, and speed 1.125 raises a field voltage of 1.5
      TestOutcome ieeet1()
      {
        TestStatus success = true;

        constexpr const char* CASE = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [],
          "devices": [{"class": "Ieeet1", "id": "EX",
                       "params": {"V": 2.0, "Tr": 0.5, "Ka": 8.0, "Ta": 0.5, "Ke": 0.5, "Te": 0.5, "Kf": 0.125, "Tf": 2.0,
                                  "Vrmin": -4.0, "Vrmax": 4.0, "E1": 1.0, "Se1": 0.0, "E2": 2.0, "Se2": 0.5,
                                  "Ispdlim": true}}]
        })";

        constexpr const char* STATE = R"({"devices": {"EX": {
          "vts": [1.0], "vr": [1.0], "efdp": [1.5], "vfx": [0.25], "vtr": [0.25], "vf": [0.0625], "ve": [0.125],
          "efd": [1.25], "ksat": [0.5],
          "vt": [2.5], "omega": [1.125], "vref": [1.5], "vs": [0.0625], "vuel": [0.03125], "voel": [-0.015625]}}})";

        const auto system = makeSystem(CASE, STATE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        using Variables = EMT::Ieeet1InternalVariables;

        auto& exciter = system->device("EX");

        success *= system->tagDifferentiable() == 0;
        success *= exciter.tag() == controllerTags({Variables::vts, Variables::vr, Variables::efdp, Variables::vfx});
        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(exciter.getResidual(Variables::vts), {0.5});
        success *= rowsEqual(exciter.getResidual(Variables::vr), {Math::antiwindup(1.0, 2.0, -4.0, 4.0)});
        success *= rowsEqual(exciter.getResidual(Variables::efdp), {0.25});
        success *= rowsEqual(exciter.getResidual(Variables::vfx), {0.03125});
        success *= rowsEqual(exciter.getResidual(Variables::vtr), {0.265625});
        success *= rowsEqual(exciter.getResidual(Variables::vf), {-0.4375});
        success *= rowsEqual(exciter.getResidual(Variables::ve), {0.375});
        success *= rowsEqual(exciter.getResidual(Variables::efd), {0.4375});
        success *= rowsEqual(exciter.getResidual(Variables::ksat), {-0.5 + Math::qramp(0.5)});
        success *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, kTol);

        // Below saturation a field voltage of 0.5 rests on a regulator output of 0.25
        const auto rest  = makeSystem(CASE, R"({"devices": {"EX": {
          "vts": [1.0], "vr": [0.25], "efdp": [0.5], "vfx": [0.03125], "vtr": [0.03125], "efd": [0.5],
          "vt": [2.0], "omega": [1.0], "vref": [1.03125]}}})");
        success         *= rest != nullptr && rest->evaluateResidual() == 0;
        if (success)
        {
          success *= atRest<Variables>(rest->device("EX"));
        }

        auto invalid                           = nlohmann::json::parse(CASE);
        invalid["devices"][0]["params"]["Ke"]  = 0.0;
        success                               *= makeSystem(invalid.dump().c_str(), "{}") == nullptr;

        return success.report(__func__);
      }

      /// With `UEL` 2 the limiter signal adds to the voltage error and the lead-lag output passes the gate
      TestOutcome esdc1a()
      {
        TestStatus success = true;

        constexpr const char* CASE = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [],
          "devices": [{"class": "Esdc1a", "id": "EX",
                       "params": {"V": 2.0, "Tr": 0.5, "Ka": 8.0, "Ta": 0.5, "Tb": 2.0, "Tc": 1.0, "Vrmin": -4.0,
                                  "Vrmax": 4.0, "Ke": 0.5, "Te": 0.5, "Kf": 0.25, "Tf1": 2.0, "Spdmlt": true, "E1": 1.0,
                                  "Se1": 0.0, "E2": 2.0, "Se2": 0.5, "UEL": 2, "exclim": false}}]
        })";

        constexpr const char* STATE = R"({"devices": {"EX": {
          "efdp": [1.5], "vc": [1.0], "vr": [1.0], "vf": [0.0625], "xll": [0.125], "ev": [0.25], "vll": [0.125],
          "vhv": [0.25], "se": [0.5], "vfe": [0.75], "efd": [1.25],
          "vt": [2.5], "omega": [1.125], "vref": [1.5], "vs": [0.0625], "vuel": [0.03125]}}})";

        const auto system = makeSystem(CASE, STATE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        using Variables = EMT::Esdc1aInternalVariables;

        auto& exciter = system->device("EX");

        // The field-voltage state rises at (1 - 0.75) / 0.5 without its lower limit
        success *= system->tagDifferentiable() == 0;
        success *= exciter.tag() == controllerTags({Variables::efdp, Variables::vc, Variables::vr, Variables::vf, Variables::xll});
        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(exciter.getResidual(Variables::efdp), {0.5});
        success *= rowsEqual(exciter.getResidual(Variables::vc), {0.5});
        success *= rowsEqual(exciter.getResidual(Variables::vr), {Math::antiwindup(1.0, 1.0, -4.0, 4.0) / 0.5});
        success *= rowsEqual(exciter.getResidual(Variables::vf), {0.03125});
        success *= rowsEqual(exciter.getResidual(Variables::xll), {0.0625});
        success *= rowsEqual(exciter.getResidual(Variables::ev), {0.28125});
        success *= rowsEqual(exciter.getResidual(Variables::vll), {0.0625});
        success *= rowsEqual(exciter.getResidual(Variables::vhv), {-0.125});
        success *= rowsEqual(exciter.getResidual(Variables::se), {-0.5 + Math::qramp(0.5)});
        success *= rowsEqual(exciter.getResidual(Variables::vfe), {0.5});
        success *= rowsEqual(exciter.getResidual(Variables::efd), {0.4375});
        success *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, kTol);

        // Below saturation a field voltage of 0.5 rests on a regulator output of 0.25
        const auto rest  = makeSystem(CASE, R"({"devices": {"EX": {
          "efdp": [0.5], "vc": [1.0], "vr": [0.25], "xll": [0.03125], "ev": [0.03125], "vll": [0.03125], "vhv": [0.03125],
          "vfe": [0.25], "efd": [0.5], "vt": [2.0], "omega": [1.0], "vref": [1.03125]}}})");
        success         *= rest != nullptr && rest->evaluateResidual() == 0;
        if (success)
        {
          success *= atRest<Variables>(rest->device("EX"));
        }

        auto invalid                            = nlohmann::json::parse(CASE);
        invalid["devices"][0]["params"]["UEL"]  = 4;
        success                                *= makeSystem(invalid.dump().c_str(), "{}") == nullptr;

        return success.report(__func__);
      }
    };
  } // namespace Testing
} // namespace GridKit
