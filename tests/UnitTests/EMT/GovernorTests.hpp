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
    };
  } // namespace Testing
} // namespace GridKit
