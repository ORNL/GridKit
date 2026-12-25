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

        const auto system = makeSystem(CASE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        auto& exciter                                       = system->device("EX");
        exciter.y(EMT::SexsPtiInternalVariables::vr)[0]     = 0.25;
        exciter.y(EMT::SexsPtiInternalVariables::efd)[0]    = 1.0;
        exciter.y(EMT::SexsPtiInternalVariables::vtr)[0]    = 0.125;
        system->input(exciter, EMT::SexsPtiInputs::vt)[0]   = 2.5;
        system->input(exciter, EMT::SexsPtiInputs::vref)[0] = 1.5;
        system->input(exciter, EMT::SexsPtiInputs::vs)[0]   = 0.0625;
        system->input(exciter, EMT::SexsPtiInputs::vuel)[0] = 0.03125;
        system->input(exciter, EMT::SexsPtiInputs::voel)[0] = -0.015625;

        using Variables = EMT::SexsPtiInternalVariables;

        success *= system->tagDifferentiable() == 0;
        success *= exciter.tag() == controllerTags({Variables::vr, Variables::efd});
        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(exciter.getResidual(Variables::vr), {-0.1875});
        success *= rowsEqual(exciter.getResidual(Variables::efd), {Math::antiwindup(1.0, -3.0, -4.0, 4.0)});
        success *= rowsEqual(exciter.getResidual(Variables::vtr), {0.203125});
        success *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, kTol);

        // A voltage error of 0.125 rests at a field voltage of the gain times the error
        const auto rest  = makeSystem(CASE, nlohmann::json::parse(R"({"buses": {}, "devices": {"EX": {"vt": [2.5], "vref": [1.375], "vs": [0.0], "vuel": [0.0], "voel": [0.0], "efd": [1.0]}}})"));
        success         *= rest != nullptr && rest->evaluateResidual() == 0;
        if (success)
        {
          success *= atRest<Variables>(rest->device("EX"));
        }

        auto invalid = nlohmann::json::parse(CASE);
        invalid["devices"][0]["params"].erase("Tb");
        success *= makeSystem(invalid.dump().c_str()) == nullptr;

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

        const auto system = makeSystem(CASE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        auto& exciter                                       = system->device("EX");
        exciter.y(EMT::Ieeet1InternalVariables::vts)[0]     = 1.0;
        exciter.y(EMT::Ieeet1InternalVariables::vr)[0]      = 1.0;
        exciter.y(EMT::Ieeet1InternalVariables::efdp)[0]    = 1.5;
        exciter.y(EMT::Ieeet1InternalVariables::vfx)[0]     = 0.25;
        exciter.y(EMT::Ieeet1InternalVariables::vtr)[0]     = 0.25;
        exciter.y(EMT::Ieeet1InternalVariables::vf)[0]      = 0.0625;
        exciter.y(EMT::Ieeet1InternalVariables::ve)[0]      = 0.125;
        exciter.y(EMT::Ieeet1InternalVariables::efd)[0]     = 1.25;
        exciter.y(EMT::Ieeet1InternalVariables::ksat)[0]    = 0.5;
        system->input(exciter, EMT::Ieeet1Inputs::vt)[0]    = 2.5;
        system->input(exciter, EMT::Ieeet1Inputs::omega)[0] = 1.125;
        system->input(exciter, EMT::Ieeet1Inputs::vref)[0]  = 1.5;
        system->input(exciter, EMT::Ieeet1Inputs::vs)[0]    = 0.0625;
        system->input(exciter, EMT::Ieeet1Inputs::vuel)[0]  = 0.03125;
        system->input(exciter, EMT::Ieeet1Inputs::voel)[0]  = -0.015625;

        using Variables = EMT::Ieeet1InternalVariables;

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
        const auto rest  = makeSystem(CASE, nlohmann::json::parse(R"({"buses": {}, "devices": {"EX": {"vt": [2.0], "omega": [1.0], "vref": [1.03125], "vs": [0.0], "vuel": [0.0], "voel": [0.0], "efd": [0.5]}}})"));
        success         *= rest != nullptr && rest->evaluateResidual() == 0;
        if (success)
        {
          success *= atRest<Variables>(rest->device("EX"));
        }

        auto invalid                           = nlohmann::json::parse(CASE);
        invalid["devices"][0]["params"]["Ke"]  = 0.0;
        success                               *= makeSystem(invalid.dump().c_str()) == nullptr;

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

        const auto system = makeSystem(CASE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        auto& exciter                                       = system->device("EX");
        exciter.y(EMT::Esdc1aInternalVariables::efdp)[0]    = 1.5;
        exciter.y(EMT::Esdc1aInternalVariables::vc)[0]      = 1.0;
        exciter.y(EMT::Esdc1aInternalVariables::vr)[0]      = 1.0;
        exciter.y(EMT::Esdc1aInternalVariables::vf)[0]      = 0.0625;
        exciter.y(EMT::Esdc1aInternalVariables::xll)[0]     = 0.125;
        exciter.y(EMT::Esdc1aInternalVariables::ev)[0]      = 0.25;
        exciter.y(EMT::Esdc1aInternalVariables::vll)[0]     = 0.125;
        exciter.y(EMT::Esdc1aInternalVariables::vhv)[0]     = 0.25;
        exciter.y(EMT::Esdc1aInternalVariables::se)[0]      = 0.5;
        exciter.y(EMT::Esdc1aInternalVariables::vfe)[0]     = 0.75;
        exciter.y(EMT::Esdc1aInternalVariables::efd)[0]     = 1.25;
        system->input(exciter, EMT::Esdc1aInputs::vt)[0]    = 2.5;
        system->input(exciter, EMT::Esdc1aInputs::omega)[0] = 1.125;
        system->input(exciter, EMT::Esdc1aInputs::vref)[0]  = 1.5;
        system->input(exciter, EMT::Esdc1aInputs::vs)[0]    = 0.0625;
        system->input(exciter, EMT::Esdc1aInputs::vuel)[0]  = 0.03125;

        using Variables = EMT::Esdc1aInternalVariables;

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
        const auto rest  = makeSystem(CASE, nlohmann::json::parse(R"({"buses": {}, "devices": {"EX": {"vt": [2.0], "omega": [1.0], "vref": [1.03125], "vs": [0.0], "vuel": [0.0], "efd": [0.5]}}})"));
        success         *= rest != nullptr && rest->evaluateResidual() == 0;
        if (success)
        {
          success *= atRest<Variables>(rest->device("EX"));
        }

        auto invalid                            = nlohmann::json::parse(CASE);
        invalid["devices"][0]["params"]["UEL"]  = 4;
        success                                *= makeSystem(invalid.dump().c_str()) == nullptr;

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

        const auto system = makeSystem(CASE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        auto& exciter                                        = system->device("EX");
        exciter.y(EMT::Exst1PtiInternalVariables::vc)[0]     = 1.0;
        exciter.y(EMT::Exst1PtiInternalVariables::xll)[0]    = 0.125;
        exciter.y(EMT::Exst1PtiInternalVariables::va)[0]     = 1.0;
        exciter.y(EMT::Exst1PtiInternalVariables::xf)[0]     = 0.5;
        exciter.y(EMT::Exst1PtiInternalVariables::vi)[0]     = 0.25;
        exciter.y(EMT::Exst1PtiInternalVariables::efd)[0]    = 1.25;
        system->input(exciter, EMT::Exst1PtiInputs::vt)[0]   = 2.5;
        system->input(exciter, EMT::Exst1PtiInputs::ifd)[0]  = 1.0;
        system->input(exciter, EMT::Exst1PtiInputs::vref)[0] = 1.5;
        system->input(exciter, EMT::Exst1PtiInputs::vs)[0]   = 0.0625;
        system->input(exciter, EMT::Exst1PtiInputs::vuel)[0] = 0.03125;
        system->input(exciter, EMT::Exst1PtiInputs::voel)[0] = -0.015625;

        using Variables = EMT::Exst1PtiInternalVariables;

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
        success                               *= makeSystem(invalid.dump().c_str()) == nullptr;

        const auto rest  = makeSystem(CASE, nlohmann::json::parse(R"({"buses": {}, "devices": {"EX": {"vt": [2.0], "ifd": [0.25], "vref": [1.125], "vs": [0.0], "vuel": [0.0], "voel": [0.0], "efd": [1.0]}}})"));
        success         *= rest && rest->evaluateResidual() == 0 && atRest<EMT::Exst1PtiInternalVariables>(rest->device("EX"), kTol);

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

        const auto system = makeSystem(CASE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        auto& exciter                                      = system->device("EX");
        exciter.y(EMT::Esst1aInternalVariables::vc)[0]     = 1.0;
        exciter.y(EMT::Esst1aInternalVariables::xll)[0]    = 0.125;
        exciter.y(EMT::Esst1aInternalVariables::xll1)[0]   = 0.125;
        exciter.y(EMT::Esst1aInternalVariables::va)[0]     = 1.0;
        exciter.y(EMT::Esst1aInternalVariables::xf)[0]     = 0.5;
        exciter.y(EMT::Esst1aInternalVariables::vi)[0]     = 0.25;
        exciter.y(EMT::Esst1aInternalVariables::vll)[0]    = 0.1875;
        exciter.y(EMT::Esst1aInternalVariables::vg)[0]     = 0.75;
        exciter.y(EMT::Esst1aInternalVariables::efd)[0]    = 1.25;
        system->input(exciter, EMT::Esst1aInputs::vt)[0]   = 2.5;
        system->input(exciter, EMT::Esst1aInputs::ifd)[0]  = 1.0;
        system->input(exciter, EMT::Esst1aInputs::vref)[0] = 1.5;
        system->input(exciter, EMT::Esst1aInputs::vs)[0]   = 0.0625;
        system->input(exciter, EMT::Esst1aInputs::vuel)[0] = 0.03125;
        system->input(exciter, EMT::Esst1aInputs::voel)[0] = 2.0;

        using Variables = EMT::Esst1aInternalVariables;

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
        success                                *= makeSystem(invalid.dump().c_str()) == nullptr;

        const auto rest  = makeSystem(CASE, nlohmann::json::parse(R"({"buses": {}, "devices": {"EX": {"vt": [2.0], "ifd": [0.25], "vref": [1.125], "vs": [0.0], "vuel": [0.0], "voel": [4.0], "efd": [1.0]}}})"));
        success         *= rest && rest->evaluateResidual() == 0 && atRest<EMT::Esst1aInternalVariables>(rest->device("EX"), kTol);

        return success.report(__func__);
      }

      /// A voltage error of 0.25 through the voltage regulator, and a field regulator output of 0.75 on a source voltage of 2
      TestOutcome esst4b()
      {
        TestStatus success = true;

        constexpr const char* CASE = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 3, "kv": 0.002}}],
          "devices": [{"class": "Esst4b", "id": "EX", "ports": {"bus": 1},
                       "params": {"V": 2.0, "S": 2.0, "Tr": 0.5, "Kpr": 2.0, "Kir": 1.0, "Ta": 0.5, "Kim": 0.5,
                                  "Kg": 0.5, "Ki": 1.5, "Kc": 0.25}}]
        })";

        const auto system = makeSystem(CASE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        auto& exciter                                            = system->device("EX");
        exciter.y(EMT::Esst4bInternalVariables::vc)[0]           = 1.0;
        exciter.y(EMT::Esst4bInternalVariables::xr)[0]           = 0.25;
        exciter.y(EMT::Esst4bInternalVariables::va)[0]           = 1.0;
        exciter.y(EMT::Esst4bInternalVariables::xm)[0]           = 0.25;
        exciter.y(EMT::Esst4bInternalVariables::vb)[0]           = 2.0;
        exciter.y(EMT::Esst4bInternalVariables::efd)[0]          = 1.0;
        system->input(exciter, EMT::Esst4bSignalInputs::vt)[0]   = 2.5;
        system->input(exciter, EMT::Esst4bSignalInputs::i)[1]    = -0.5;
        system->input(exciter, EMT::Esst4bSignalInputs::i)[2]    = 0.5;
        system->input(exciter, EMT::Esst4bSignalInputs::ifd)[0]  = 1.0;
        system->input(exciter, EMT::Esst4bSignalInputs::vref)[0] = 1.25;
        system->input(exciter, EMT::Esst4bSignalInputs::voel)[0] = 4.0;

        auto v = system->bus("1").y(EMT::BusInternalVariables::v);
        v[0]   = 1.0;
        v[1]   = -0.5;
        v[2]   = -0.5;

        using Variables = EMT::Esst4bInternalVariables;

        // The voltage is on the alpha axis and the current on the negative beta axis.
        const RealT source = std::sqrt(3.0 / 8.0) + 1.5 / std::numbers::sqrt2_v<RealT>;

        success *= system->tagDifferentiable() == 0;
        success *= exciter.tag() == controllerTags({Variables::vc, Variables::xr, Variables::va, Variables::xm});
        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(system->bus("1").getResidual(EMT::BusInternalVariables::v), {0.0, 0.0, 0.0});
        success *= rowsEqual(exciter.getResidual(Variables::vc), {0.5});
        success *= rowsEqual(exciter.getResidual(Variables::xr), {Math::antiwindup(0.75, 0.25, -1.0, 1.0)});
        success *= rowsEqual(exciter.getResidual(Variables::va), {(Math::clamp(0.75, -1.0, 1.0) - 1.0) / 0.5});
        success *= rowsEqual(exciter.getResidual(Variables::xm), {Math::antiwindup(0.75, 0.25, 0.0, 1.0)});
        success *= rowsEqual(exciter.getResidual(Variables::vb), {-2.0 + source - 0.25 / std::numbers::sqrt3_v<RealT>});
        success *= rowsEqual(exciter.getResidual(Variables::efd), {-1.0 + 2.0 * Math::min(Math::clamp(0.75, 0.0, 1.0), 4.0)});
        success *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, EXCITER_TOL);

        auto invalid = nlohmann::json::parse(CASE);
        invalid["devices"][0]["params"].erase("S");
        success *= makeSystem(invalid.dump().c_str()) == nullptr;

        const auto rest  = makeSystem(CASE, nlohmann::json::parse(R"({"buses": {"1": {"v": [1.0, -0.5, -0.5]}}, "devices": {"EX": {"vt": [2.0], "i": [0.0, -0.5, 0.5], "ifd": [1.0], "vref": [1.0], "vs": [0.0], "vuel": [0.0], "voel": [4.0], "efd": [1.0]}}})"));
        success         *= rest && rest->evaluateResidual() == 0 && atRest<EMT::Esst4bInternalVariables>(rest->device("EX"), kTol);

        return success.report(__func__);
      }

    private:
      /// The smooth limits of the field voltage raise the round-off of the difference, which passes at 1e-10 and not at 1e-11
      static constexpr RealT EXCITER_TOL = 1.0e-10;
    };
  } // namespace Testing
} // namespace GridKit
