/**
 * @file RenewableControlTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Residuals and Jacobians of EMT renewable controls.
 */

#pragma once

#include <numbers>
#include <vector>

#include <nlohmann/json.hpp>

#include <GridKit/CommonMath.hpp>

#include "SystemCases.hpp"

namespace GridKit
{
  namespace Testing
  {
    class RenewableControlTests : private SystemCases
    {
    public:
      /// A terminal voltage of 1, within the voltage band, with an active power of 0.5625 and a reactive power of -0.28125
      TestOutcome reecb()
      {
        TestStatus success = true;

        constexpr const char* CASE = R"({
          "params": {"freq_base": 60.0, "va_base": 2.0},
          "buses": [],
          "devices": [{"class": "Reecb", "id": "REEC",
                       "params": {"V": 1.0, "mva": 1.0e-6, "Vref0": 1.0, "Trv": 0.5, "Tp": 0.5, "Tiq": 0.5, "Tpord": 0.5,
                                  "Imax": 1.0}}]
        })";

        constexpr const char* STATE = R"({"devices": {"REEC": {
          "vmeas": [0.75], "pmeas": [0.25], "qv": [0.25], "pord": [0.5], "vsafe": [0.75], "sdip": [1.0],
          "iqv": [0.125], "qref": [0.125], "eq": [0.125], "vpiq": [1.0], "rpord": [0.25], "ilcap": [0.75],
          "iqmax": [0.875], "ipmax": [0.5], "iqraw": [0.25], "iqcmd": [0.25], "ipcmd": [0.25],
          "vt": [1.0], "p": [0.5625], "q": [-0.28125], "qext": [0.125], "pref": [0.375]}}})";

        const auto system = makeSystem(CASE, STATE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        using Variables = EMT::ReecbInternalVariables;

        auto& control = system->device("REEC");

        success *= system->tagDifferentiable() == 0;
        success *= control.tag() == controllerTags({Variables::vmeas, Variables::pmeas, Variables::xpiq, Variables::xpiv, Variables::qv, Variables::pord});

        const auto near = [&control](Variables variable, RealT value)
        { return isEqual(control.getResidual(variable)[0], value, kTol); };

        // The rating is 0.5 on the system base, which the commands and the references are on, so the commands are
        // 0.5 on the rating. The reactive current has priority
        success *= system->evaluateResidual() == 0;
        success *= near(Variables::vmeas, 0.5);
        success *= near(Variables::pmeas, 0.0);
        success *= near(Variables::qref, 0.125);
        success *= near(Variables::eq, -0.125);
        success *= near(Variables::rpord, 0.25);
        success *= near(Variables::iqmax, 0.125);
        success *= near(Variables::ipmax, 0.25);
        success *= near(Variables::iqraw, 0.125);
        success *= near(Variables::iqcmd, -0.25);
        success *= near(Variables::ipcmd, 0.0);
        success *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, PLANT_TOL);

        // With the power-factor reference and the reactive PI the power filter and the reactive error follow their inputs
        auto selected                               = nlohmann::json::parse(CASE);
        selected["devices"][0]["params"]["PfFlag"]  = true;
        selected["devices"][0]["params"]["QFlag"]   = true;
        selected["devices"][0]["params"]["VFlag"]   = true;
        const auto active                           = makeSystem(selected.dump().c_str(), STATE);
        success                                    *= active != nullptr && active->evaluateResidual() == 0;
        if (success)
        {
          auto& controlled = active->device("REEC");

          success *= isEqual(controlled.getResidual(Variables::pmeas)[0], 0.625, kTol);
          success *= isEqual(controlled.getResidual(Variables::eq)[0], 0.28125, kTol);
        }

        // At the voltage reference the order follows its reference, and the reactive current its command over the voltage
        const auto rest  = makeSystem(CASE, R"({"devices": {"REEC": {
          "vmeas": [1.0], "pmeas": [0.5], "qv": [0.25], "pord": [0.5], "vsafe": [1.0], "sdip": [1.0], "qref": [0.25],
          "vpiq": [0.9], "ilcap": [1.0], "iqmax": [1.0], "ipmax": [1.0], "iqraw": [0.25], "iqcmd": [0.125],
          "ipcmd": [0.25], "vt": [1.0], "p": [0.5], "q": [0.25], "qext": [0.125], "pref": [0.25]}}})");
        success         *= rest != nullptr && rest->evaluateResidual() == 0;
        if (success)
        {
          auto& rested = rest->device("REEC");

          // The current limit is the smooth root of the current circle, which its own row gives
          rested.y(Variables::ilcap)[0] += rested.getResidual(Variables::ilcap)[0];
          rested.y(Variables::ipmax)[0]  = rested.y(Variables::ilcap)[0];

          // The smooth voltage band is 4.4e-16 below one at 0.15 from its edges
          constexpr RealT BAND_TOL = 1.0e-15;

          success *= rest->evaluateResidual() == 0;
          success *= atRest<Variables>(rested, BAND_TOL);
        }

        auto invalid = nlohmann::json::parse(CASE);
        invalid["devices"][0]["params"].erase("Vref0");
        success *= makeSystem(invalid.dump().c_str(), "{}") == nullptr;

        return success.report(__func__);
      }

      /// The state of `reecb` at speed 1.125, which raises the active-power command, under a reactive-current limit of the voltage
      TestOutcome reeca()
      {
        TestStatus success = true;

        constexpr const char* CASE = R"({
          "params": {"freq_base": 60.0, "va_base": 2.0},
          "buses": [],
          "devices": [{"class": "Reeca", "id": "REEC",
                       "params": {"V": 1.0, "mva": 1.0e-6, "Vref0": 1.0, "Trv": 0.5, "Tp": 0.5, "Tiq": 0.5, "Tpord": 0.5,
                                  "Imax": 1.0, "Pflag": true, "Vq1": 0.5, "Iq1": 0.25, "Vq2": 1.0, "Iq2": 0.75,
                                  "Vq3": 1.5, "Iq3": 0.75, "Vq4": 2.0, "Iq4": 0.75}}]
        })";

        constexpr const char* STATE = R"({"devices": {"REEC": {
          "vmeas": [0.75], "pmeas": [0.25], "qv": [0.25], "pord": [0.5], "vsafe": [0.75], "sdip": [1.0],
          "iqv": [0.125], "qref": [0.125], "eq": [0.125], "vpiq": [1.0], "rpord": [0.25], "ilcap": [0.75],
          "iqmax": [0.875], "ipmax": [0.5], "iqraw": [0.25], "iqcmd": [0.25], "ipcmd": [0.25],
          "vt": [1.0], "p": [0.5625], "q": [-0.28125], "qext": [0.125], "pref": [0.375], "omega": [1.125]}}})";

        const auto system = makeSystem(CASE, STATE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        using Variables = EMT::ReecaInternalVariables;

        auto& control = system->device("REEC");

        success *= system->tagDifferentiable() == 0;
        success *= control.tag() == controllerTags({Variables::vmeas, Variables::pmeas, Variables::xpiq, Variables::xpiv, Variables::qv, Variables::pord});

        const auto near = [&control](Variables variable, RealT value)
        { return isEqual(control.getResidual(variable)[0], value, kTol); };

        // The order rises at (1.125 * 0.75 - 0.5) / 0.5, and the limit of the voltage of 0.75 is below the current limit
        success *= system->evaluateResidual() == 0;
        success *= near(Variables::rpord, 0.4375);
        success *= near(Variables::iqmax, -0.875 + Math::min(0.25 + Math::linseg(0.75, 0.5, 1.0, 0.5), 1.0));
        success *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, PLANT_TOL);

        auto invalid                              = nlohmann::json::parse(CASE);
        invalid["devices"][0]["params"]["Thld2"]  = 0.5;
        success                                  *= makeSystem(invalid.dump().c_str(), "{}") == nullptr;

        return success.report(__func__);
      }

      /// A line drop of 1.28 + j 0.96 turns a unit voltage with powers (0.5, -0.25) into a compensated voltage of magnitude 1
      TestOutcome repca()
      {
        TestStatus success = true;

        constexpr const char* CASE = R"({
          "params": {"freq_base": 60.0, "va_base": 2.0},
          "buses": [],
          "devices": [{"class": "Repca", "id": "PLANT",
                       "params": {"V": 1.0, "mva": 1.0e-6, "VcompFlag": false, "Freqflag": true, "Tfltr": 0.5, "Tfv": 2.0,
                                  "Tft": 1.0, "Tp": 0.5, "Tlag": 2.0, "Kc": 0.5, "Rc": 1.28, "Xc": 0.96}}]
        })";

        constexpr const char* STATE = R"({"devices": {"PLANT": {
          "vmeas": [0.75], "qmeas": [-0.5], "xqpi": [0.125], "xqlag": [0.25], "pmeas": [0.25], "xppi": [0.25],
          "xplag": [0.5], "vldc": [0.75], "vdroop": [0.5], "vctrl": [0.375], "sfrz": [1.0], "erq": [0.125],
          "erqdb": [0.125], "erqlim": [0.125], "qpi": [0.75], "qext": [0.1875], "ep": [0.125], "eplim": [0.125],
          "ppi": [1.0], "pext": [0.125],
          "v": [1.0], "p": [0.5], "q": [-0.25], "vref": [1.0], "pref": [0.25], "freqref": [1.0]}}})";

        constexpr RealT OMEGA_BASE = TWO<RealT> * std::numbers::pi_v<RealT> * 60.0;

        const auto system = makeSystem(CASE, STATE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        using RepcaT    = EMT::Repca<RealT, IdxT>;
        using Variables = EMT::RepcaInternalVariables;

        auto& plant = system->device<RepcaT>("PLANT");

        system->input(plant, EMT::RepcaInputs::omega)[0] = OMEGA_BASE;

        success *= system->tagDifferentiable() == 0;
        success *= plant.tag() == controllerTags({Variables::vmeas, Variables::qmeas, Variables::xqpi, Variables::xqlag, Variables::pmeas, Variables::xppi, Variables::xplag});

        const auto near = [&plant](Variables variable, RealT value)
        { return isEqual(plant.getResidual(variable)[0], value, kTol); };

        // The frequency is at its reference. The rating is 0.5 on the system base, which the commands and the power
        // references are on
        success *= system->evaluateResidual() == 0;
        success *= near(Variables::vmeas, -0.75);
        success *= near(Variables::qmeas, 0.0);
        success *= near(Variables::xqlag, 0.25);
        success *= near(Variables::pmeas, 0.5);
        success *= near(Variables::xplag, 0.25);
        success *= near(Variables::vldc, 0.25);
        success *= near(Variables::vdroop, 0.375);
        success *= near(Variables::vctrl, 0.125);
        success *= near(Variables::erq, 0.125);
        success *= near(Variables::qext, 0.25);
        success *= near(Variables::ef, 0.0);
        success *= near(Variables::ep, 0.125);
        success *= near(Variables::pext, 0.25);

        // The quotient in the line drop raises the truncation of the difference, which passes at 1e-9 and not at 1e-10
        constexpr RealT REPCA_TOL  = 1.0e-9;
        success                   *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, REPCA_TOL);

        // With the droop voltage and the active power at their references, the commands rest at the integrators
        const auto rest  = makeSystem(CASE, R"({"devices": {"PLANT": {
          "vmeas": [0.875], "qmeas": [-0.25], "xqpi": [0.25], "xqlag": [0.25], "pmeas": [0.5], "xppi": [0.5],
          "xplag": [0.5], "vldc": [1.0], "vdroop": [0.875], "vctrl": [0.875], "sfrz": [1.0], "qpi": [0.25],
          "qext": [0.125], "ppi": [0.5], "pext": [0.25],
          "v": [1.0], "p": [0.5], "q": [-0.25], "vref": [0.875], "pref": [0.25], "freqref": [1.0]}}})");
        success         *= rest != nullptr;
        if (success)
        {
          auto& rested = rest->device<RepcaT>("PLANT");

          rest->input(rested, EMT::RepcaInputs::omega)[0] = OMEGA_BASE;

          success *= rest->evaluateResidual() == 0;
          success *= atRest<Variables>(rested);
        }

        // Without `Freqflag` the active-power path is zero, and without `RefFlag` the filter of the voltage rests and
        // that of the reactive power follows it
        auto disabled                                 = nlohmann::json::parse(CASE);
        disabled["devices"][0]["params"]["Freqflag"]  = false;
        disabled["devices"][0]["params"]["RefFlag"]   = false;
        const auto idle                               = makeSystem(disabled.dump().c_str(), STATE);
        success                                      *= idle != nullptr;
        if (success)
        {
          auto& idled = idle->device<RepcaT>("PLANT");

          idle->input(idled, EMT::RepcaInputs::omega)[0] = OMEGA_BASE;

          success *= idle->evaluateResidual() == 0;
          success *= isEqual(idled.getResidual(Variables::vmeas)[0], 0.0, kTol);
          success *= isEqual(idled.getResidual(Variables::qmeas)[0], 0.5, kTol);
          success *= isEqual(idled.getResidual(Variables::pmeas)[0], 0.0, kTol);
          success *= isEqual(idled.getResidual(Variables::ep)[0], -0.125, kTol);
          success *= isEqual(idled.getResidual(Variables::pext)[0], -0.25, kTol);
        }

        auto invalid                             = nlohmann::json::parse(CASE);
        invalid["devices"][0]["params"]["Qmin"]  = 2.0;
        success                                 *= makeSystem(invalid.dump().c_str(), "{}") == nullptr;

        return success.report(__func__);
      }

    private:
      /// The per-unit bases of the renewable controls raise the round-off of the difference, which passes at 1e-9 and not at 1e-10
      static constexpr RealT PLANT_TOL = 1.0e-9;
    };
  } // namespace Testing
} // namespace GridKit
