/**
 * @file RenewableControlTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Residuals and Jacobians of EMT renewable controls.
 */

#pragma once

#include <numbers>
#include <vector>

#include <nlohmann/json.hpp>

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

        const auto setVariables = [](SystemT& model)
        {
          auto& device                                    = model.device("REEC");
          device.y(EMT::ReecbInternalVariables::vmeas)[0] = 0.75;
          device.y(EMT::ReecbInternalVariables::pmeas)[0] = 0.25;
          device.y(EMT::ReecbInternalVariables::qv)[0]    = 0.25;
          device.y(EMT::ReecbInternalVariables::pord)[0]  = 0.5;
          device.y(EMT::ReecbInternalVariables::vsafe)[0] = 0.75;
          device.y(EMT::ReecbInternalVariables::sdip)[0]  = 1.0;
          device.y(EMT::ReecbInternalVariables::iqv)[0]   = 0.125;
          device.y(EMT::ReecbInternalVariables::qref)[0]  = 0.125;
          device.y(EMT::ReecbInternalVariables::eq)[0]    = 0.125;
          device.y(EMT::ReecbInternalVariables::vpiq)[0]  = 1.0;
          device.y(EMT::ReecbInternalVariables::rpord)[0] = 0.25;
          device.y(EMT::ReecbInternalVariables::ilcap)[0] = 0.75;
          device.y(EMT::ReecbInternalVariables::iqmax)[0] = 0.875;
          device.y(EMT::ReecbInternalVariables::ipmax)[0] = 0.5;
          device.y(EMT::ReecbInternalVariables::iqraw)[0] = 0.25;
          device.y(EMT::ReecbInternalVariables::iqcmd)[0] = 0.25;
          device.y(EMT::ReecbInternalVariables::ipcmd)[0] = 0.25;
          model.input(device, EMT::ReecbInputs::vt)[0]    = 1.0;
          model.input(device, EMT::ReecbInputs::p)[0]     = 0.5625;
          model.input(device, EMT::ReecbInputs::q)[0]     = -0.28125;
          model.input(device, EMT::ReecbInputs::qext)[0]  = 0.125;
          model.input(device, EMT::ReecbInputs::pref)[0]  = 0.375;
        };

        const auto system = makeSystem(CASE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        setVariables(*system);

        using Variables = EMT::ReecbInternalVariables;

        auto& control = system->device("REEC");

        success *= system->tagDifferentiable() == 0;
        success *= control.tag() == controllerTags({Variables::vmeas, Variables::pmeas, Variables::xpiq, Variables::xpiv, Variables::qv, Variables::pord});

        const auto near = [&control](Variables variable, RealT value)
        { return isEqual(control.getResidual(variable)[0], value, kTol); };

        // The rating is 0.5 on the system base, which the commands and the references are on, so the commands are
        // 0.5 on the rating. The reactive current has priority
        success              *= system->evaluateResidual() == 0;
        const RealT capacity  = control.y(Variables::ilcap)[0] + control.getResidual(Variables::ilcap)[0];

        success *= near(Variables::vmeas, 0.5);
        success *= near(Variables::pmeas, 0.0);
        success *= near(Variables::qref, 0.125);
        success *= near(Variables::eq, -0.125);
        success *= near(Variables::rpord, 0.25);
        success *= near(Variables::iqmax, 0.125);
        success *= near(Variables::ipmax, capacity - 0.5);
        success *= near(Variables::iqraw, 0.125);
        success *= near(Variables::iqcmd, -0.25);
        success *= near(Variables::ipcmd, 0.5 / 0.75 - 0.5);
        success *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, PLANT_TOL);

        // With the power-factor reference and the reactive PI the power filter and the reactive error follow their inputs
        auto selected                               = nlohmann::json::parse(CASE);
        selected["devices"][0]["params"]["PfFlag"]  = true;
        selected["devices"][0]["params"]["QFlag"]   = true;
        selected["devices"][0]["params"]["VFlag"]   = true;
        selected["devices"][0]["params"]["Pqflag"]  = true;
        const auto active                           = makeSystem(selected.dump().c_str());
        success                                    *= active != nullptr;
        if (success)
        {
          setVariables(*active);
          success          *= active->evaluateResidual() == 0;
          auto& controlled  = active->device("REEC");

          success *= isEqual(controlled.getResidual(Variables::pmeas)[0], 0.625, kTol);
          success *= isEqual(controlled.getResidual(Variables::eq)[0], 0.28125, kTol);

          // With active priority, negative trial limits must not reverse the reactive-current bounds.
          controlled.y(Variables::ilcap)[0] = -0.25;
          controlled.y(Variables::iqmax)[0] = -0.5;
          controlled.y(Variables::ipmax)[0] = -0.5;
          controlled.y(Variables::iqraw)[0] = 1.25;
          controlled.y(Variables::iqcmd)[0] = 0.125;

          success *= active->evaluateResidual() == 0;
          success *= isEqual(controlled.getResidual(Variables::iqmax)[0], capacity + 0.5, kTol);
          success *= isEqual(controlled.getResidual(Variables::iqcmd)[0], capacity - 0.25, kTol);
          success *= isEqual(controlled.getResidual(Variables::ipcmd)[0], 0.5 / 0.75 - 0.5, kTol);
        }

        // At the voltage reference the order follows its reference, and the reactive current its command over the voltage
        const auto state                            = nlohmann::json::parse(R"({"buses": {}, "devices": {"REEC": {"vt": [1.0], "p": [0.5], "q": [0.25], "qext": [0.125], "pfaref": [0.0], "pref": [0.25], "ipcmd": [0.25], "iqcmd": [0.125]}}})");
        const auto rest                             = makeSystem(CASE, state);
        success                                    *= rest && atRest<Variables>(rest->device("REEC"), kTol);
        selected["devices"][0]["params"]["PfFlag"]  = false;
        const auto pi                               = makeSystem(selected.dump().c_str(), state);
        success                                    *= pi && atRest<Variables>(pi->device("REEC"), kTol);

        auto invalid = nlohmann::json::parse(CASE);
        invalid["devices"][0]["params"].erase("Vref0");
        success *= makeSystem(invalid.dump().c_str()) == nullptr;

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

        const auto setVariables = [](SystemT& model)
        {
          auto& device                                    = model.device("REEC");
          device.y(EMT::ReecaInternalVariables::vmeas)[0] = 0.75;
          device.y(EMT::ReecaInternalVariables::pmeas)[0] = 0.25;
          device.y(EMT::ReecaInternalVariables::qv)[0]    = 0.25;
          device.y(EMT::ReecaInternalVariables::pord)[0]  = 0.5;
          device.y(EMT::ReecaInternalVariables::vsafe)[0] = 0.75;
          device.y(EMT::ReecaInternalVariables::sdip)[0]  = 1.0;
          device.y(EMT::ReecaInternalVariables::iqv)[0]   = 0.125;
          device.y(EMT::ReecaInternalVariables::qref)[0]  = 0.125;
          device.y(EMT::ReecaInternalVariables::eq)[0]    = 0.125;
          device.y(EMT::ReecaInternalVariables::vpiq)[0]  = 1.0;
          device.y(EMT::ReecaInternalVariables::rpord)[0] = 0.25;
          device.y(EMT::ReecaInternalVariables::ilcap)[0] = 0.75;
          device.y(EMT::ReecaInternalVariables::iqmax)[0] = -0.25;
          device.y(EMT::ReecaInternalVariables::ipmax)[0] = -0.5;
          device.y(EMT::ReecaInternalVariables::iqraw)[0] = 0.75;
          device.y(EMT::ReecaInternalVariables::iqcmd)[0] = 0.25;
          device.y(EMT::ReecaInternalVariables::ipcmd)[0] = 0.25;
          model.input(device, EMT::ReecaInputs::vt)[0]    = 1.0;
          model.input(device, EMT::ReecaInputs::p)[0]     = 0.5625;
          model.input(device, EMT::ReecaInputs::q)[0]     = -0.28125;
          model.input(device, EMT::ReecaInputs::qext)[0]  = 0.125;
          model.input(device, EMT::ReecaInputs::pref)[0]  = 0.375;
          model.input(device, EMT::ReecaInputs::omega)[0] = 1.125;
        };

        const auto system = makeSystem(CASE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        setVariables(*system);

        using Variables = EMT::ReecaInternalVariables;

        auto& control = system->device("REEC");

        success *= system->tagDifferentiable() == 0;
        success *= control.tag() == controllerTags({Variables::vmeas, Variables::pmeas, Variables::xpiq, Variables::xpiv, Variables::qv, Variables::pord});

        const auto near = [&control](Variables variable, RealT value)
        { return isEqual(control.getResidual(variable)[0], value, kTol); };

        // At 0.75 pu the voltage curve limits reactive current to 0.5 pu despite negative trial limits.
        success *= system->evaluateResidual() == 0;
        success *= near(Variables::rpord, 0.4375);
        success *= near(Variables::iqmax, 0.75);
        success *= near(Variables::iqcmd, 0.0);
        success *= near(Variables::ipcmd, 0.5 / 0.75 - 0.5);
        success *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, PLANT_TOL);

        // Active current at its rating and a zero voltage limit leave no reactive capacity.
        auto limited                               = nlohmann::json::parse(CASE);
        limited["devices"][0]["params"]["Pqflag"]  = true;
        limited["devices"][0]["params"]["Iq1"]     = 0.0;
        const auto active                          = makeSystem(limited.dump().c_str());
        success                                   *= active != nullptr;
        if (success)
        {
          setVariables(*active);
          auto& controlled                   = active->device("REEC");
          controlled.y(Variables::vmeas)[0]  = 0.25;
          controlled.y(Variables::ipcmd)[0]  = 0.5;
          success                           *= active->evaluateResidual() == 0;
          success                           *= isEqual(controlled.getResidual(Variables::iqmax)[0], 0.25, kTol);
          success                           *= isEqual(controlled.getResidual(Variables::iqcmd)[0], -0.5, kTol);
        }

        auto invalid                              = nlohmann::json::parse(CASE);
        invalid["devices"][0]["params"]["Thld2"]  = 0.5;
        success                                  *= makeSystem(invalid.dump().c_str()) == nullptr;

        const auto rest  = makeSystem(CASE, nlohmann::json::parse(R"({"buses": {}, "devices": {"REEC": {"vt": [1.0], "p": [0.5], "q": [0.25], "qext": [0.125], "pfaref": [0.0], "pref": [0.25], "omega": [1.0], "ipcmd": [0.25], "iqcmd": [0.125]}}})"));
        success         *= rest && rest->evaluateResidual() == 0 && atRest<EMT::ReecaInternalVariables>(rest->device("REEC"), kTol);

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

        const auto setVariables = [](SystemT& model)
        {
          auto& device                                      = model.device("PLANT");
          device.y(EMT::RepcaInternalVariables::vmeas)[0]   = 0.75;
          device.y(EMT::RepcaInternalVariables::qmeas)[0]   = -0.5;
          device.y(EMT::RepcaInternalVariables::xqpi)[0]    = 0.125;
          device.y(EMT::RepcaInternalVariables::xqlag)[0]   = 0.25;
          device.y(EMT::RepcaInternalVariables::pmeas)[0]   = 0.25;
          device.y(EMT::RepcaInternalVariables::xppi)[0]    = 0.25;
          device.y(EMT::RepcaInternalVariables::xplag)[0]   = 0.5;
          device.y(EMT::RepcaInternalVariables::vldc)[0]    = 0.75;
          device.y(EMT::RepcaInternalVariables::vdroop)[0]  = 0.5;
          device.y(EMT::RepcaInternalVariables::vctrl)[0]   = 0.375;
          device.y(EMT::RepcaInternalVariables::sfrz)[0]    = 1.0;
          device.y(EMT::RepcaInternalVariables::erq)[0]     = 0.125;
          device.y(EMT::RepcaInternalVariables::erqdb)[0]   = 0.125;
          device.y(EMT::RepcaInternalVariables::erqlim)[0]  = 0.125;
          device.y(EMT::RepcaInternalVariables::qpi)[0]     = 0.75;
          device.y(EMT::RepcaInternalVariables::qext)[0]    = 0.1875;
          device.y(EMT::RepcaInternalVariables::ep)[0]      = 0.125;
          device.y(EMT::RepcaInternalVariables::eplim)[0]   = 0.125;
          device.y(EMT::RepcaInternalVariables::ppi)[0]     = 1.0;
          device.y(EMT::RepcaInternalVariables::pext)[0]    = 0.125;
          model.input(device, EMT::RepcaInputs::v)[0]       = 1.0;
          model.input(device, EMT::RepcaInputs::p)[0]       = 0.5;
          model.input(device, EMT::RepcaInputs::q)[0]       = -0.25;
          model.input(device, EMT::RepcaInputs::vref)[0]    = 1.0;
          model.input(device, EMT::RepcaInputs::pref)[0]    = 0.25;
          model.input(device, EMT::RepcaInputs::freqref)[0] = 1.0;
        };

        constexpr RealT OMEGA_BASE = TWO<RealT> * std::numbers::pi_v<RealT> * 60.0;

        const auto system = makeSystem(CASE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        setVariables(*system);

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
        const auto rest  = makeSystem(CASE, nlohmann::json::parse(R"({"buses": {}, "devices": {"PLANT": {"v": [1.0], "p": [0.5], "q": [-0.25], "omega": [376.99111843077515], "vref": [0.875], "pref": [0.25], "qref": [0.0], "freqref": [1.0], "pext": [0.25], "qext": [0.125]}}})"));
        success         *= rest != nullptr;
        if (success)
        {
          auto& rested = rest->device<RepcaT>("PLANT");

          success *= rest->evaluateResidual() == 0;
          success *= atRest<Variables>(rested);
        }

        // Without `Freqflag` the active-power path is zero, and without `RefFlag` the filter of the voltage rests and
        // that of the reactive power follows it
        auto disabled                                 = nlohmann::json::parse(CASE);
        disabled["devices"][0]["params"]["Freqflag"]  = false;
        disabled["devices"][0]["params"]["RefFlag"]   = false;
        const auto idle                               = makeSystem(disabled.dump().c_str());
        success                                      *= idle != nullptr;
        if (success)
        {
          setVariables(*idle);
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
        success                                 *= makeSystem(invalid.dump().c_str()) == nullptr;

        return success.report(__func__);
      }

    private:
      /// The per-unit bases of the renewable controls raise the round-off of the difference, which passes at 1e-9 and not at 1e-10
      static constexpr RealT PLANT_TOL = 1.0e-9;
    };
  } // namespace Testing
} // namespace GridKit
