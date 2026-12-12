/**
 * @file ExciterTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Residuals and Jacobians of EMT exciters.
 */

#pragma once

#include <cmath>
#include <numbers>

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

      /// A terminal voltage of 1.25 against a reference of 1.5 and three added signals, with a rectifier drop of 0.25
      TestOutcome exst1Pti()
      {
        TestStatus success = true;

        constexpr const char* CASE = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [],
          "devices": [{"class": "Exst1Pti", "id": "EX",
                       "params": {"V": 2.0, "Tr": 0.5, "Vimax": 1.0, "Vimin": -1.0, "Tc": 1.0, "Tb": 2.0, "Ka": 8.0,
                                  "Ta": 0.5, "Vrmax": 4.0, "Vrmin": -4.0, "Kc": 0.25, "Kf": 0.5, "Tf": 2.0}}]
        })";

        constexpr const char* STATE = R"({"devices": {"EX": {
          "vc": [1.0], "xll": [0.125], "va": [1.0], "xf": [0.5], "vi": [0.25], "efd": [1.25],
          "vt": [2.5], "ifd": [1.0], "vref": [1.5], "vs": [0.0625], "vuel": [0.03125], "voel": [-0.015625]}}})";

        const auto system = makeSystem(CASE, STATE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        using Variables = EMT::Exst1PtiInternalVariables;

        auto& exciter = system->device("EX");

        success *= system->tagDifferentiable() == 0;
        success *= exciter.tag() == controllerTags({Variables::vc, Variables::xll, Variables::va, Variables::xf});
        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(exciter.getResidual(Variables::vc), {0.5});
        success *= rowsEqual(exciter.getResidual(Variables::xll), {0.0625});
        success *= rowsEqual(exciter.getResidual(Variables::va), {1.0});
        success *= rowsEqual(exciter.getResidual(Variables::xf), {0.25});
        success *= rowsEqual(exciter.getResidual(Variables::vi), {-0.25 + Math::clamp(0.453125, -1.0, 1.0)});
        success *= rowsEqual(exciter.getResidual(Variables::efd), {-1.25 + Math::clamp(1.0, -5.25, 4.75)});
        success *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, EXCITER_TOL);

        auto invalid                           = nlohmann::json::parse(CASE);
        invalid["devices"][0]["params"]["Ka"]  = 0.0;
        success                               *= makeSystem(invalid.dump().c_str(), "{}") == nullptr;

        return success.report(__func__);
      }

      /// With `UEL` and `VOS` 1 the limiter and stabilizer signals add to the voltage error, and a field current of 1 exceeds its limit of 0.5
      TestOutcome esst1a()
      {
        TestStatus success = true;

        constexpr const char* CASE = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [],
          "devices": [{"class": "Esst1a", "id": "EX",
                       "params": {"V": 2.0, "Tr": 0.5, "Tc": 1.0, "Tb": 2.0, "Tc1": 1.0, "Tb1": 2.0, "Ka": 8.0, "Ta": 0.5, "Vamax": 4.0, "Vamin": -4.0, "Vrmax": 4.0,
                                  "Vrmin": -4.0, "Kc": 0.25, "Kf": 0.5, "Tf": 2.0, "Klr": 0.5, "Ilr": 0.5}}]
        })";

        constexpr const char* STATE = R"({"devices": {"EX": {
          "vc": [1.0], "xll": [0.125], "xll1": [0.125], "va": [1.0], "xf": [0.5], "vi": [0.25], "vll": [0.1875],
          "vg": [0.75], "efd": [1.25],
          "vt": [2.5], "ifd": [1.0], "vref": [1.5], "vs": [0.0625], "vuel": [0.03125], "voel": [2.0]}}})";

        const auto system = makeSystem(CASE, STATE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        using Variables = EMT::Esst1aInternalVariables;

        auto& exciter = system->device("EX");

        success *= system->tagDifferentiable() == 0;
        success *= exciter.tag() == controllerTags({Variables::vc, Variables::xll, Variables::xll1, Variables::va, Variables::xf});
        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(exciter.getResidual(Variables::vc), {0.5});
        success *= rowsEqual(exciter.getResidual(Variables::xll), {0.0625});
        success *= rowsEqual(exciter.getResidual(Variables::xll1), {0.03125});
        success *= rowsEqual(exciter.getResidual(Variables::va), {Math::antiwindup(1.0, 0.25, -4.0, 4.0) / 0.5});
        success *= rowsEqual(exciter.getResidual(Variables::xf), {0.125});
        success *= rowsEqual(exciter.getResidual(Variables::vi), {-0.25 + Math::clamp(0.53125, -1.0, 1.0)});
        success *= rowsEqual(exciter.getResidual(Variables::vll), {0.0});
        success *= rowsEqual(exciter.getResidual(Variables::vg), {-0.75 + Math::min(1.0 - 0.5 * Math::ramp(0.5), 2.0)});
        success *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, kTol);

        auto invalid                            = nlohmann::json::parse(CASE);
        invalid["devices"][0]["params"]["VOS"]  = 3;
        success                                *= makeSystem(invalid.dump().c_str(), "{}") == nullptr;

        return success.report(__func__);
      }

      /// A voltage error of 0.25 through the voltage regulator, and a field regulator output of 0.75 on a source voltage of 2
      TestOutcome esst4b()
      {
        TestStatus success = true;

        constexpr const char* CASE = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [],
          "devices": [{"class": "Esst4b", "id": "EX",
                       "params": {"V": 2.0, "S": 2.0, "Tr": 0.5, "Kpr": 2.0, "Kir": 1.0, "Ta": 0.5, "Kim": 0.5,
                                  "Kg": 0.5, "Ki": 1.5, "Kc": 0.25}}]
        })";

        constexpr const char* STATE = R"({"devices": {"EX": {
          "vc": [1.0], "xr": [0.25], "va": [1.0], "xm": [0.25], "vb": [2.0], "efd": [1.0],
          "vt": [2.5], "v": [1.0, -0.5, -0.5], "i": [0.0, -0.5, 0.5], "ifd": [1.0], "vref": [1.25],
          "voel": [4.0]}}})";

        const auto system = makeSystem(CASE, STATE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        using Variables = EMT::Esst4bInternalVariables;

        auto& exciter = system->device("EX");

        // The voltage is on the alpha axis and the current on the negative beta axis.
        const RealT source = std::sqrt(3.0 / 8.0) + 1.5 / std::numbers::sqrt2_v<RealT>;

        success *= system->tagDifferentiable() == 0;
        success *= exciter.tag() == controllerTags({Variables::vc, Variables::xr, Variables::va, Variables::xm});
        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(exciter.getResidual(Variables::vc), {0.5});
        success *= rowsEqual(exciter.getResidual(Variables::xr), {Math::antiwindup(0.75, 0.25, -1.0, 1.0)});
        success *= rowsEqual(exciter.getResidual(Variables::va), {(Math::clamp(0.75, -1.0, 1.0) - 1.0) / 0.5});
        success *= rowsEqual(exciter.getResidual(Variables::xm), {Math::antiwindup(0.75, 0.25, 0.0, 1.0)});
        success *= rowsEqual(exciter.getResidual(Variables::vb), {-2.0 + source - 0.25 / std::numbers::sqrt3_v<RealT>});
        success *= rowsEqual(exciter.getResidual(Variables::efd), {-1.0 + 2.0 * Math::min(Math::clamp(0.75, 0.0, 1.0), 4.0)});
        success *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, EXCITER_TOL);

        auto invalid = nlohmann::json::parse(CASE);
        invalid["devices"][0]["params"].erase("S");
        success *= makeSystem(invalid.dump().c_str(), "{}") == nullptr;

        return success.report(__func__);
      }

    private:
      /// The smooth limits of the field voltage raise the round-off of the difference, which passes at 1e-10 and not at 1e-11
      static constexpr RealT EXCITER_TOL = 1.0e-10;
    };
  } // namespace Testing
} // namespace GridKit
