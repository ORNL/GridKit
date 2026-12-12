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

        const auto system = makeSystem(
            CASE, R"({"devices": {"GOV": {"ptx": [0.25], "pv": [0.5], "pm": [0.75], "omega": [1.125], "pref": [0.75]}}})");

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        using Variables = EMT::Tgov1InternalVariables;

        auto& governor = system->device("GOV");

        // The turbine rating is 2 on the system base, which the reference and the mechanical power are on
        success *= system->tagDifferentiable() == 0;
        success *= governor.tag() == controllerTags({Variables::ptx, Variables::pv});
        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(governor.getResidual(Variables::ptx), {0.125});
        success *= rowsEqual(governor.getResidual(Variables::pv), {Math::antiwindup(0.5, 0.5, 0.0, 1.0) / 0.5});
        success *= rowsEqual(governor.getResidual(Variables::pm), {-0.375});
        success *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, kTol);

        // At synchronous speed the valve rests at the reference over the droop
        const auto rest = makeSystem(
            CASE, R"({"devices": {"GOV": {"ptx": [0.5], "pv": [0.5], "pm": [1.0], "omega": [1.0], "pref": [0.25]}}})");
        success *= rest != nullptr && rest->evaluateResidual() == 0;
        if (success)
        {
          success *= atRest<Variables>(rest->device("GOV"));
        }

        auto invalid                          = nlohmann::json::parse(CASE);
        invalid["devices"][0]["params"]["R"]  = 0.0;
        success                              *= makeSystem(invalid.dump().c_str(), "{}") == nullptr;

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

        constexpr const char* STATE = R"({"devices": {"GOV": {
          "xvalve": [0.25], "xflow": [0.5], "xtemp": [0.75], "vload": [0.375], "vtemp": [2.0], "vlv": [0.5], "pmech": [0.75],
          "omega": [1.125], "pref": [1.5]}}})";

        const auto system = makeSystem(CASE, STATE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        using Variables = EMT::GastPtiInternalVariables;

        auto& governor = system->device("GOV");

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
        const auto rest  = makeSystem(CASE, R"({"devices": {"GOV": {
          "xvalve": [0.5], "xflow": [0.5], "xtemp": [0.5], "vload": [0.5], "vtemp": [2.0], "vlv": [0.5], "pmech": [1.0],
          "omega": [1.0], "pref": [1.0]}}})");
        success         *= rest != nullptr && rest->evaluateResidual() == 0;
        if (success)
        {
          success *= atRest<Variables>(rest->device("GOV"));
        }

        auto invalid                          = nlohmann::json::parse(CASE);
        invalid["devices"][0]["params"]["R"]  = 0.0;
        success                              *= makeSystem(invalid.dump().c_str(), "{}") == nullptr;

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

        constexpr const char* STATE = R"({"devices": {"GOV": {
          "xn": [0.25], "xf": [0.25], "c": [0.5], "g": [0.25], "q": [0.5], "omegadb": [0.125], "ef": [0.5], "fc": [0.125],
          "rc": [0.125], "pgv": [0.5], "h": [0.75], "pmech": [0.5], "omega": [1.125], "pref": [1.0], "paux": [0.5]}}})";

        const auto system = makeSystem(CASE, STATE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        using Variables = EMT::HygovInternalVariables;

        auto& governor = system->device("GOV");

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
        const auto rest  = makeSystem(CASE, R"({"devices": {"GOV": {
          "c": [0.5], "g": [0.5], "q": [0.5], "pgv": [0.5], "h": [1.0], "pmech": [1.5], "omega": [1.0], "pref": [0.5]}}})");
        success         *= rest != nullptr && rest->evaluateResidual() == 0;
        if (success)
        {
          success *= atRest<Variables>(rest->device("GOV"));
        }

        auto invalid                            = nlohmann::json::parse(CASE);
        invalid["devices"][0]["params"]["db2"]  = 0.125;
        success                                *= makeSystem(invalid.dump().c_str(), "{}") == nullptr;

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

        constexpr const char* STATE = R"({"devices": {"GOV": {
          "pgv": [0.5], "xll": [0.25], "x4": [0.5], "x5": [0.25], "x6": [0.5], "x7": [0.25], "omegadb": [0.125],
          "yomega": [0.375], "eg": [0.125], "rg": [0.25], "pgvnl": [0.5], "pmech_hp": [0.5], "pmech_lp": [0.25],
          "omega": [1.125], "pref": [1.5], "paux": [0.5]}}})";

        const auto system = makeSystem(CASE, STATE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        using Variables = EMT::Ieeeg1InternalVariables;

        auto& governor = system->device("GOV");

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
        success                                *= makeSystem(invalid.dump().c_str(), "{}") == nullptr;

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

        constexpr const char* STATE = R"({"devices": {"GOV": {
          "pmeas": [0.25], "xi": [0.25], "xact": [0.375], "xturb": [0.5], "xload": [0.75], "xldint": [0.25], "eg": [0.125],
          "fsrn": [0.5], "fsrt": [1.0], "fsr": [0.5], "pmech": [1.0],
          "omega": [1.125], "p": [1.0e6], "pref": [1.0], "paux": [0.5]}}})";

        const auto system = makeSystem(CASE, STATE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        using Variables = EMT::Ggov1InternalVariables;

        auto& governor = system->device("GOV");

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
          success *= makeSystem(selected.dump().c_str(), STATE) != nullptr;
        }
        rselect  = -0.5;
        success *= rejected(selected.dump().c_str(), STATE);
        rselect  = std::numeric_limits<std::int64_t>::min();
        success *= rejected(selected.dump().c_str(), STATE);
        rselect  = std::numeric_limits<std::uint64_t>::max();
        success *= rejected(selected.dump().c_str(), STATE);

        auto invalid                             = nlohmann::json::parse(CASE);
        invalid["devices"][0]["params"]["Teng"]  = 0.125;
        success                                 *= makeSystem(invalid.dump().c_str(), "{}") == nullptr;

        return success.report(__func__);
      }
    };
  } // namespace Testing
} // namespace GridKit
