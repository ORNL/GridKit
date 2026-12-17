/**
 * @file GovernorTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Residuals and Jacobians of EMT governors.
 */

#pragma once

#include <cstdint>
#include <limits>

#include <nlohmann/json.hpp>

#include <GridKit/CommonMath.hpp>

#include "SystemCases.hpp"

namespace GridKit
{
  namespace Testing
  {
    class GovernorTests : private SystemCases
    {
    public:
      /// A valve at 0.5 opens toward a reference of 0.375 on the turbine rating less a speed deviation of 0.125 over a droop of 0.25
      TestOutcome tgov1()
      {
        TestStatus success = true;

        constexpr const char* CASE = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [],
          "devices": [{"class": "Tgov1", "id": "GOV",
                       "params": {"Trate": 2.0, "R": 0.25, "T1": 0.5, "T2": 1.0, "T3": 2.0, "Dt": 2.0}}]
        })";

        const auto system = makeSystem(CASE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        auto& governor                                      = system->device("GOV");
        governor.y(EMT::Tgov1InternalVariables::ptx)[0]     = 0.25;
        governor.y(EMT::Tgov1InternalVariables::pv)[0]      = 0.5;
        governor.y(EMT::Tgov1InternalVariables::pm)[0]      = 0.75;
        system->input(governor, EMT::Tgov1Inputs::omega)[0] = 1.125;
        system->input(governor, EMT::Tgov1Inputs::pref)[0]  = 0.75;

        using Variables = EMT::Tgov1InternalVariables;

        // The turbine rating is 2 on the system base, which the reference and the mechanical power are on
        success *= system->tagDifferentiable() == 0;
        success *= governor.tag() == controllerTags({Variables::ptx, Variables::pv});
        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(governor.getResidual(Variables::ptx), {0.125});
        success *= rowsEqual(governor.getResidual(Variables::pv), {Math::antiwindup(0.5, 0.5, 0.0, 1.0) / 0.5});
        success *= rowsEqual(governor.getResidual(Variables::pm), {-0.375});
        success *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, kTol);

        // At synchronous speed the valve rests at the reference over the droop
        const auto rest  = makeSystem(CASE, nlohmann::json::parse(R"({"buses": {}, "devices": {"GOV": {"omega": [1.0], "pref": [0.25], "pm": [1.0]}}})"));
        success         *= rest != nullptr && rest->evaluateResidual() == 0;
        if (success)
        {
          success *= atRest<Variables>(rest->device("GOV"));
        }

        auto invalid                          = nlohmann::json::parse(CASE);
        invalid["devices"][0]["params"]["R"]  = 0.0;
        success                              *= makeSystem(invalid.dump().c_str()) == nullptr;

        return success.report(__func__);
      }

      /// A fuel demand of 0.375 is the lower of the load and temperature demands, with a reference of 0.75 on the turbine rating
      TestOutcome gastPti()
      {
        TestStatus success = true;

        constexpr const char* CASE = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [],
          "devices": [{"class": "GastPti", "id": "GOV",
                       "params": {"Trate": 2.0, "R": 0.25, "T1": 0.5, "T2": 0.25, "T3": 2.0, "At": 1.0, "Kt": 2.0,
                                  "Dturb": 2.0}}]
        })";

        const auto system = makeSystem(CASE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        auto& governor                                        = system->device("GOV");
        governor.y(EMT::GastPtiInternalVariables::xvalve)[0]  = 0.25;
        governor.y(EMT::GastPtiInternalVariables::xflow)[0]   = 0.5;
        governor.y(EMT::GastPtiInternalVariables::xtemp)[0]   = 0.75;
        governor.y(EMT::GastPtiInternalVariables::vload)[0]   = 0.375;
        governor.y(EMT::GastPtiInternalVariables::vtemp)[0]   = 2.0;
        governor.y(EMT::GastPtiInternalVariables::vlv)[0]     = 0.5;
        governor.y(EMT::GastPtiInternalVariables::pmech)[0]   = 0.75;
        system->input(governor, EMT::GastPtiInputs::omega)[0] = 1.125;
        system->input(governor, EMT::GastPtiInputs::pref)[0]  = 1.5;

        using Variables = EMT::GastPtiInternalVariables;

        // The turbine rating is 2 on the system base, which the reference and the mechanical power are on
        success *= system->tagDifferentiable() == 0;
        success *= governor.tag() == controllerTags({Variables::xvalve, Variables::xflow, Variables::xtemp});
        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(governor.getResidual(Variables::xvalve), {Math::antiwindup(0.25, 0.25, 0.0, 1.0) / 0.5});
        success *= rowsEqual(governor.getResidual(Variables::xflow), {-1.0});
        success *= rowsEqual(governor.getResidual(Variables::xtemp), {-0.125});
        success *= rowsEqual(governor.getResidual(Variables::vload), {-0.03125});
        success *= rowsEqual(governor.getResidual(Variables::vtemp), {-0.5});
        success *= rowsEqual(governor.getResidual(Variables::vlv), {-0.5 + Math::min(0.375, 2.0)});
        success *= rowsEqual(governor.getResidual(Variables::pmech), {-0.125});
        success *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, kTol);

        // At synchronous speed the fuel follows the load demand, which is below the temperature demand of 2
        const auto rest  = makeSystem(CASE, nlohmann::json::parse(R"({"buses": {}, "devices": {"GOV": {"omega": [1.0], "pref": [1.0], "pmech": [1.0]}}})"));
        success         *= rest != nullptr && rest->evaluateResidual() == 0;
        if (success)
        {
          success *= atRest<Variables>(rest->device("GOV"));
        }

        auto invalid                          = nlohmann::json::parse(CASE);
        invalid["devices"][0]["params"]["R"]  = 0.0;
        success                              *= makeSystem(invalid.dump().c_str()) == nullptr;

        return success.report(__func__);
      }

      /// A head of 0.75 under a dam head of 1 accelerates the flow, and a flow of 0.5 at a gate power of 0.5 lowers the head
      TestOutcome hygov()
      {
        TestStatus success = true;

        constexpr const char* CASE = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [],
          "devices": [{"class": "Hygov", "id": "GOV",
                       "params": {"Trate": 2.0, "Rperm": 0.5, "Rtemp": 0.5, "Tr": 2.0, "Tf": 0.5, "Tg": 0.5, "Velm": 0.25,
                                  "Tw": 2.0, "At": 2.0, "Dturb": 0.5, "Qnl": 0.125, "Tn": 0.5, "Tnp": 1.0}}]
        })";

        const auto system = makeSystem(CASE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        auto& governor                                      = system->device("GOV");
        governor.y(EMT::HygovInternalVariables::xn)[0]      = 0.25;
        governor.y(EMT::HygovInternalVariables::xf)[0]      = 0.25;
        governor.y(EMT::HygovInternalVariables::c)[0]       = 0.5;
        governor.y(EMT::HygovInternalVariables::g)[0]       = 0.25;
        governor.y(EMT::HygovInternalVariables::q)[0]       = 0.5;
        governor.y(EMT::HygovInternalVariables::omegadb)[0] = 0.125;
        governor.y(EMT::HygovInternalVariables::ef)[0]      = 0.5;
        governor.y(EMT::HygovInternalVariables::fc)[0]      = 0.125;
        governor.y(EMT::HygovInternalVariables::rc)[0]      = 0.125;
        governor.y(EMT::HygovInternalVariables::pgv)[0]     = 0.5;
        governor.y(EMT::HygovInternalVariables::h)[0]       = 0.75;
        governor.y(EMT::HygovInternalVariables::pmech)[0]   = 0.5;
        system->input(governor, EMT::HygovInputs::omega)[0] = 1.125;
        system->input(governor, EMT::HygovInputs::pref)[0]  = 1.0;
        system->input(governor, EMT::HygovInputs::paux)[0]  = 0.5;

        using Variables = EMT::HygovInternalVariables;

        // The turbine rating is 2 on the system base, so the references add to 0.75 on it. The speed lead-lag output
        // is 0.1875
        success *= system->tagDifferentiable() == 0;
        success *= governor.tag() == controllerTags({Variables::xn, Variables::xf, Variables::c, Variables::g, Variables::q});
        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(governor.getResidual(Variables::xn), {-0.125});
        success *= rowsEqual(governor.getResidual(Variables::xf), {0.5});
        success *= rowsEqual(governor.getResidual(Variables::c), {Math::antiwindup(0.5, 0.125, 0.0, 1.0)});
        success *= rowsEqual(governor.getResidual(Variables::g), {0.5});
        success *= rowsEqual(governor.getResidual(Variables::q), {0.125});
        success *= rowsEqual(governor.getResidual(Variables::ef), {-0.1875});
        success *= rowsEqual(governor.getResidual(Variables::fc), {0.5625});
        success *= rowsEqual(governor.getResidual(Variables::h), {-0.0625});
        success *= rowsEqual(governor.getResidual(Variables::pmech), {0.296875});
        success *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, kTol);

        // At synchronous speed and the dam head, a gate of 0.5 passes a flow of 0.5 and the droop meets the reference
        const auto rest  = makeSystem(CASE, nlohmann::json::parse(R"({"buses": {}, "devices": {"GOV": {"omega": [1.0], "pref": [0.5], "paux": [0.0], "pmech": [1.5]}}})"));
        success         *= rest != nullptr && rest->evaluateResidual() == 0;
        if (success)
        {
          success *= atRest<Variables>(rest->device("GOV"));
        }

        // With zero droop and flat gate power, damping makes power decrease as the gate opens.
        auto  flat      = nlohmann::json::parse(CASE);
        auto& params    = flat["devices"][0]["params"];
        params["Rperm"] = 0.0;
        for (int k = 0; k < 6; ++k)
        {
          params["Gv" + std::to_string(k)]  = 0.2 * k;
          params["Pgv" + std::to_string(k)] = 0.5;
        }
        const auto state   = nlohmann::json::parse(R"({"buses": {}, "devices": {"GOV": {"omega": [1.01], "pref": [0.02], "paux": [0.0], "pmech": [1.4975]}}})");
        const auto damped  = makeSystem(flat.dump().c_str(), state);
        success           *= damped && rowsEqual(damped->device("GOV").y(Variables::g), {0.25}, kTol);

        auto invalid                            = nlohmann::json::parse(CASE);
        invalid["devices"][0]["params"]["db2"]  = 0.125;
        success                                *= makeSystem(invalid.dump().c_str()) == nullptr;

        return success.report(__func__);
      }

      /// A speed deviation of 0.125 through a gain of 4 and a lead-lag, and four turbine stages on a rating of 2
      TestOutcome ieeeg1()
      {
        TestStatus success = true;

        constexpr const char* CASE = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [],
          "devices": [{"class": "Ieeeg1", "id": "GOV",
                       "params": {"Trate": 2.0, "K": 4.0, "T1": 2.0, "T2": 1.0, "T3": 0.5, "Uo": 0.5, "Uc": -0.5, "T4": 0.5,
                                  "K1": 0.25, "K2": 0.125, "T5": 2.0, "K3": 0.25, "K4": 0.125, "T6": 0.5, "K5": 0.25,
                                  "T7": 0.5, "K7": 0.25}}]
        })";

        const auto system = makeSystem(CASE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        auto& governor                                        = system->device("GOV");
        governor.y(EMT::Ieeeg1InternalVariables::pgv)[0]      = 0.5;
        governor.y(EMT::Ieeeg1InternalVariables::xll)[0]      = 0.25;
        governor.y(EMT::Ieeeg1InternalVariables::x4)[0]       = 0.5;
        governor.y(EMT::Ieeeg1InternalVariables::x5)[0]       = 0.25;
        governor.y(EMT::Ieeeg1InternalVariables::x6)[0]       = 0.5;
        governor.y(EMT::Ieeeg1InternalVariables::x7)[0]       = 0.25;
        governor.y(EMT::Ieeeg1InternalVariables::omegadb)[0]  = 0.125;
        governor.y(EMT::Ieeeg1InternalVariables::yomega)[0]   = 0.375;
        governor.y(EMT::Ieeeg1InternalVariables::eg)[0]       = 0.125;
        governor.y(EMT::Ieeeg1InternalVariables::rg)[0]       = 0.25;
        governor.y(EMT::Ieeeg1InternalVariables::pgvnl)[0]    = 0.5;
        governor.y(EMT::Ieeeg1InternalVariables::pmech_hp)[0] = 0.5;
        governor.y(EMT::Ieeeg1InternalVariables::pmech_lp)[0] = 0.25;
        system->input(governor, EMT::Ieeeg1Inputs::omega)[0]  = 1.125;
        system->input(governor, EMT::Ieeeg1Inputs::pref)[0]   = 1.5;
        system->input(governor, EMT::Ieeeg1Inputs::paux)[0]   = 0.5;

        using Variables = EMT::Ieeeg1InternalVariables;

        // The turbine rating is 2 on the system base, which the references and the mechanical powers are on
        success *= system->tagDifferentiable() == 0;
        success *= governor.tag() == controllerTags({Variables::pgv, Variables::xll, Variables::x4, Variables::x5, Variables::x6, Variables::x7});
        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(governor.getResidual(Variables::xll), {0.125});
        success *= rowsEqual(governor.getResidual(Variables::x5), {0.125});
        success *= rowsEqual(governor.getResidual(Variables::x6), {-0.5});
        success *= rowsEqual(governor.getResidual(Variables::x7), {0.5});
        success *= rowsEqual(governor.getResidual(Variables::eg), {0.0});
        success *= rowsEqual(governor.getResidual(Variables::pmech_hp), {0.125});
        success *= rowsEqual(governor.getResidual(Variables::pmech_lp), {-0.03125});
        success *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, kTol);

        auto invalid                            = nlohmann::json::parse(CASE);
        invalid["devices"][0]["params"]["Eps"]  = 0.125;
        success                                *= makeSystem(invalid.dump().c_str()) == nullptr;

        const auto rest  = makeSystem(CASE, nlohmann::json::parse(R"({"buses": {}, "devices": {"GOV": {"omega": [1.0], "pref": [1.0], "paux": [0.0], "pmech_hp": [1.0], "pmech_lp": [0.25]}}})"));
        success         *= rest && rest->evaluateResidual() == 0 && atRest<EMT::Ieeeg1InternalVariables>(rest->device("GOV"), kTol);

        return success.report(__func__);
      }

      /// A valve stroke of 0.375 at speed 1.125 passes a fuel flow of 0.421875, and the measured power rises toward 0.5
      TestOutcome ggov1()
      {
        TestStatus success = true;

        constexpr const char* CASE = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [],
          "devices": [{"class": "Ggov1", "id": "GOV",
                       "params": {"Trate": 2.0, "R": 0.25, "Tpelec": 0.5, "Kpgov": 2.0, "Kigov": 1.0, "Kdgov": 0.5,
                                  "Tdgov": 0.5, "Kturb": 2.0, "Wfnl": 0.25, "Tb": 0.5, "Tc": 0.25, "Kpload": 2.0,
                                  "Kiload": 1.0, "Ka": 2.0, "Ta": 0.5}}]
        })";

        const auto system = makeSystem(CASE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        auto& governor                                      = system->device("GOV");
        governor.y(EMT::Ggov1InternalVariables::pmeas)[0]   = 0.25;
        governor.y(EMT::Ggov1InternalVariables::xi)[0]      = 0.25;
        governor.y(EMT::Ggov1InternalVariables::xact)[0]    = 0.375;
        governor.y(EMT::Ggov1InternalVariables::xturb)[0]   = 0.5;
        governor.y(EMT::Ggov1InternalVariables::xload)[0]   = 0.75;
        governor.y(EMT::Ggov1InternalVariables::xldint)[0]  = 0.25;
        governor.y(EMT::Ggov1InternalVariables::eg)[0]      = 0.125;
        governor.y(EMT::Ggov1InternalVariables::fsrn)[0]    = 0.5;
        governor.y(EMT::Ggov1InternalVariables::fsrt)[0]    = 1.0;
        governor.y(EMT::Ggov1InternalVariables::fsr)[0]     = 0.5;
        governor.y(EMT::Ggov1InternalVariables::pmech)[0]   = 1.0;
        system->input(governor, EMT::Ggov1Inputs::omega)[0] = 1.125;
        system->input(governor, EMT::Ggov1Inputs::p)[0]     = 1000000.0;
        system->input(governor, EMT::Ggov1Inputs::pref)[0]  = 1.0;
        system->input(governor, EMT::Ggov1Inputs::paux)[0]  = 0.5;

        using Variables = EMT::Ggov1InternalVariables;

        // The turbine rating is 2 on the system base, which the references and the mechanical power are on
        success *= system->tagDifferentiable() == 0;
        success *= governor.tag() == controllerTags({Variables::pmeas, Variables::xd, Variables::xi, Variables::xact, Variables::xturb, Variables::xtemp, Variables::xload, Variables::xldint, Variables::xmw, Variables::xacc, Variables::xfsr});
        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(governor.getResidual(Variables::pmeas), {0.5});
        success *= rowsEqual(governor.getResidual(Variables::xd), {0.25});
        success *= rowsEqual(governor.getResidual(Variables::xi), {0.125});
        success *= rowsEqual(governor.getResidual(Variables::xturb), {-0.15625});
        success *= rowsEqual(governor.getResidual(Variables::xldint), {0.125});
        success *= rowsEqual(governor.getResidual(Variables::xacc), {0.25});
        success *= rowsEqual(governor.getResidual(Variables::fsrn), {0.125});
        success *= rowsEqual(governor.getResidual(Variables::fsrt), {-0.5});
        success *= rowsEqual(governor.getResidual(Variables::pmech), {-0.078125});
        success *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, kTol);

        auto  selected = nlohmann::json::parse(CASE);
        auto& rselect  = selected["devices"][0]["params"]["Rselect"];
        for (const int selection : {-2, -1, 0, 1})
        {
          rselect  = selection;
          success *= makeSystem(selected.dump().c_str()) != nullptr;
        }
        rselect  = -0.5;
        success *= rejected(selected.dump().c_str());
        rselect  = std::numeric_limits<std::int64_t>::min();
        success *= rejected(selected.dump().c_str());
        rselect  = std::numeric_limits<std::uint64_t>::max();
        success *= rejected(selected.dump().c_str());

        auto invalid                             = nlohmann::json::parse(CASE);
        invalid["devices"][0]["params"]["Teng"]  = 0.125;
        success                                 *= makeSystem(invalid.dump().c_str()) == nullptr;

        const auto rest  = makeSystem(CASE, nlohmann::json::parse(R"({"buses": {}, "devices": {"GOV": {"omega": [1.0], "p": [1000000.0], "pref": [0.25000003443291635], "paux": [0.0], "pmwset": [1.0], "pmech": [1.0]}}})"));
        success         *= rest && rest->evaluateResidual() == 0 && atRest<EMT::Ggov1InternalVariables>(rest->device("GOV"), kTol);

        return success.report(__func__);
      }
    };
  } // namespace Testing
} // namespace GridKit
