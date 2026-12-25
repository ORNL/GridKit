/**
 * @file ConverterControlTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Residuals and Jacobians of EMT converter controls.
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
    class ConverterControlTests : private SystemCases
    {
      static constexpr RealT JACOBIAN_TOL = 1.0e-8;

    public:
      /// Orders and voltages within the largest modulation signal
      TestOutcome currentControl()
      {
        TestStatus success = true;

        constexpr const char* CASE = R"({
          "params": {"freq_base": 60.0, "va_base": 2.0},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 1, "kv": 0.001}}, {"number": 2, "class": "Bus", "params": {"N": 1, "kv": 0.001}}],
          "devices": [{"class": "CurrentControl", "id": "C1", "ports": {"vpos": 1, "vneg": 2}, "params": {"V": 1.0, "Kp": 0.5, "Ki": 2.0, "L": 0.25, "C": 0.5, "G": 0.5, "Tv": 0.5, "Mmax": 1.0}}]
        })";

        const auto system = makeSystem(CASE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        using Variables = EMT::CurrentControlInternalVariables;
        using Inputs    = EMT::CurrentControlSignalInputs;

        auto& control                                       = system->device("C1");
        system->bus("1").y(EMT::BusInternalVariables::v)[0] = 4.0;
        system->bus("2").y(EMT::BusInternalVariables::v)[0] = -4.0;
        control.y(Variables::xdq)[0]                        = 0.25;
        control.y(Variables::xdq)[1]                        = 0.125;
        control.y(Variables::vf)[0]                         = 1.0;
        control.y(Variables::vf)[1]                         = 0.5;
        control.y(Variables::mdq)[0]                        = 0.25;
        control.y(Variables::mdq)[1]                        = 0.125;
        system->input(control, Inputs::vdq)[0]              = 1.5;
        system->input(control, Inputs::vdq)[1]              = 0.25;
        system->input(control, Inputs::idq)[0]              = 0.5;
        system->input(control, Inputs::idq)[1]              = 0.25;
        system->input(control, Inputs::omega)[0]            = 2.0;
        system->input(control, Inputs::ipcmd)[0]            = 0.0;
        system->input(control, Inputs::iqcmd)[0]            = 0.0;

        success *= system->tagDifferentiable() == 0;
        success *= control.tag() == std::vector<bool>{true, true, true, true, false, false};
        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(control.getResidual(Variables::xdq), {-1.0, 2.0}, kTol);
        success *= rowsEqual(control.getResidual(Variables::vf), {0.5, -0.25}, kTol);
        success *= rowsEqual(control.getResidual(Variables::mdq), {-0.03125, 0.21875}, kTol);
        success *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, JACOBIAN_TOL);

        constexpr RealT REL_TOL = 1.0e-3;

        success *= system->setAbsoluteTolerance(REL_TOL) == 0;
        success *= rowsEqual(control.absoluteTolerance(Variables::xdq), {REL_TOL, REL_TOL});
        success *= rowsEqual(control.absoluteTolerance(Variables::mdq), {REL_TOL, REL_TOL});

        // The capacitor takes the currents at zero orders, and the DC link requires a positive voltage
        auto       state  = nlohmann::json::parse(R"({"buses": {"1": {"v": [4.0]}, "2": {"v": [-4.0]}}, "devices": {"C1": {"vdq": [1.0, 0.0], "idq": [0.5, 1.0], "omega": [2.0], "ipcmd": [0.0], "iqcmd": [0.0], "mdq": [0.5, 0.25]}}})");
        const auto rest   = makeSystem(CASE, state);
        success          *= rest && rest->evaluateResidual() == 0 && atRest<Variables>(rest->device("C1"), kTol);

        state["devices"]["C1"]["idq"]  = {0.0, 1.0};
        success                       *= failsInitialization(CASE, state);

        state["devices"]["C1"]["idq"]  = {0.5, 1.0};
        state["buses"]                 = nlohmann::json::parse(R"({"1": {"v": [-4.0]}, "2": {"v": [4.0]}})");
        success                       *= failsInitialization(CASE, state);

        return success.report(__func__);
      }

      /// A DC voltage of 1 above its reference and a reactive power of 0.25 below it
      TestOutcome dcLinkControl()
      {
        TestStatus success = true;

        constexpr const char* CASE = R"({
          "params": {"freq_base": 60.0, "va_base": 2.0},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 1, "kv": 0.001}}, {"number": 2, "class": "Bus", "params": {"N": 1, "kv": 0.001}}],
          "devices": [{"class": "DcLinkControl", "id": "C1", "ports": {"vpos": 1, "vneg": 2}, "params": {"Kvp": 0.25, "Kvi": 0.5, "Kqp": 0.5, "Kqi": 1.0, "Imax": 4.0}}]
        })";

        const auto system = makeSystem(CASE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        using Variables = EMT::DcLinkControlInternalVariables;
        using Inputs    = EMT::DcLinkControlSignalInputs;

        auto& control                                       = system->device("C1");
        system->bus("1").y(EMT::BusInternalVariables::v)[0] = 3.0;
        system->bus("2").y(EMT::BusInternalVariables::v)[0] = -1.0;
        control.y(Variables::xv)[0]                         = 0.25;
        control.y(Variables::xq)[0]                         = 0.125;
        control.y(Variables::ipcmd)[0]                      = 0.25;
        control.y(Variables::iqcmd)[0]                      = 0.5;
        system->input(control, Inputs::vref)[0]             = 3.0;
        system->input(control, Inputs::q)[0]                = 1.0;
        system->input(control, Inputs::qref)[0]             = 0.75;

        success *= system->tagDifferentiable() == 0;
        success *= control.tag() == controllerTags({Variables::xv, Variables::xq});
        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(control.getResidual(Variables::xv), {0.0}, kTol);
        success *= rowsEqual(control.getResidual(Variables::xq), {0.75}, kTol);
        success *= rowsEqual(control.getResidual(Variables::ipcmd), {0.25}, kTol);
        success *= rowsEqual(control.getResidual(Variables::iqcmd), {-0.25}, kTol);
        success *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, JACOBIAN_TOL);

        // The voltage and the reactive power are at their references
        auto       state  = nlohmann::json::parse(R"({"buses": {"1": {"v": [3.0]}, "2": {"v": [-1.0]}}, "devices": {"C1": {"vref": [4.0], "q": [1.0], "qref": [0.5], "ipcmd": [0.5], "iqcmd": [0.25]}}})");
        const auto rest   = makeSystem(CASE, state);
        success          *= rest && rest->evaluateResidual() == 0 && atRest<Variables>(rest->device("C1"), kTol);

        state["devices"]["C1"]["vref"]  = {3.0};
        success                        *= failsInitialization(CASE, state);

        return success.report(__func__);
      }

      /// A power of 2 from the low side, above its reference
      TestOutcome dcPowerControl()
      {
        TestStatus success = true;

        constexpr const char* CASE = R"({
          "params": {"freq_base": 60.0, "va_base": 2.0},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 1, "kv": 0.001}}, {"number": 2, "class": "Bus", "params": {"N": 1, "kv": 0.001}}],
          "devices": [{"class": "DcPowerControl", "id": "C1", "ports": {"vlow": 1, "vneg": 2}, "params": {"Tp": 0.5, "Kp": 0.25, "Ki": 0.5}}]
        })";

        const auto system = makeSystem(CASE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        using Variables = EMT::DcPowerControlInternalVariables;
        using Inputs    = EMT::DcPowerControlSignalInputs;

        auto& control                                       = system->device("C1");
        system->bus("1").y(EMT::BusInternalVariables::v)[0] = 3.0;
        system->bus("2").y(EMT::BusInternalVariables::v)[0] = -1.0;
        control.y(Variables::p)[0]                          = 1.5;
        control.y(Variables::x)[0]                          = 0.25;
        control.y(Variables::duty)[0]                       = 0.375;
        system->input(control, Inputs::i)[0]                = 1.0;
        system->input(control, Inputs::pref)[0]             = 1.0;

        success *= system->tagDifferentiable() == 0;
        success *= control.tag() == controllerTags({Variables::p, Variables::x});
        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(control.getResidual(Variables::p), {1.0}, kTol);
        success *= rowsEqual(control.getResidual(Variables::x), {0.25}, kTol);
        success *= rowsEqual(control.getResidual(Variables::duty), {0.0}, kTol);
        success *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, JACOBIAN_TOL);

        // The power is at its reference
        auto       state  = nlohmann::json::parse(R"({"buses": {"1": {"v": [3.0]}, "2": {"v": [-1.0]}}, "devices": {"C1": {"i": [1.0], "pref": [2.0], "duty": [0.5]}}})");
        const auto rest   = makeSystem(CASE, state);
        success          *= rest && rest->evaluateResidual() == 0 && atRest<Variables>(rest->device("C1"), kTol);

        state["devices"]["C1"]["pref"]  = {1.0};
        success                        *= failsInitialization(CASE, state);

        return success.report(__func__);
      }

      /// A rise of the voltage of 0.5 with a rise of the power of 0.25
      TestOutcome mppt()
      {
        TestStatus success = true;

        constexpr const char* CASE = R"({
          "params": {"freq_base": 60.0, "va_base": 2.0},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 1, "kv": 0.001}}, {"number": 2, "class": "Bus", "params": {"N": 1, "kv": 0.001}}],
          "devices": [{"class": "Mppt", "id": "C1", "ports": {"vpos": 1, "vneg": 2}, "params": {"Tp": 0.5, "Veps": 0.5, "Km": 2.0, "Kp": 0.5, "Ki": 0.25}}]
        })";

        const auto system = makeSystem(CASE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        using Variables = EMT::MpptInternalVariables;
        using Inputs    = EMT::MpptSignalInputs;

        auto& control                                       = system->device("C1");
        system->bus("1").y(EMT::BusInternalVariables::v)[0] = 3.0;
        system->bus("2").y(EMT::BusInternalVariables::v)[0] = -1.0;
        control.y(Variables::v)[0]                          = 3.5;
        control.y(Variables::p)[0]                          = 1.75;
        control.y(Variables::vref)[0]                       = 3.0;
        control.y(Variables::x)[0]                          = 0.5;
        control.y(Variables::pref)[0]                       = 0.5;
        system->input(control, Inputs::i)[0]                = 1.0;

        success *= system->tagDifferentiable() == 0;
        success *= control.tag() == controllerTags({Variables::v, Variables::p, Variables::vref, Variables::x});
        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(control.getResidual(Variables::v), {1.0}, kTol);
        success *= rowsEqual(control.getResidual(Variables::p), {0.5}, kTol);
        success *= rowsEqual(control.getResidual(Variables::vref), {0.5}, kTol);
        success *= rowsEqual(control.getResidual(Variables::x), {0.125}, kTol);
        success *= rowsEqual(control.getResidual(Variables::pref), {0.25}, kTol);
        success *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, JACOBIAN_TOL);

        // The controller starts at any voltage of the array
        const auto state  = nlohmann::json::parse(R"({"buses": {"1": {"v": [3.0]}, "2": {"v": [-1.0]}}, "devices": {"C1": {"i": [1.0], "pref": [0.5]}}})");
        const auto rest   = makeSystem(CASE, state);
        success          *= rest && rest->evaluateResidual() == 0 && atRest<Variables>(rest->device("C1"), kTol);

        return success.report(__func__);
      }

      /// Frequency support at a voltage of 1, with a power within the current limit
      TestOutcome mmcControl()
      {
        TestStatus success = true;

        constexpr const char* CASE = R"({
          "params": {"freq_base": 60.0, "va_base": 2.0},
          "buses": [],
          "devices": [{"class": "MmcControl", "id": "C1", "ports": {}, "params": {"V": 1.0, "Imax": 4.0, "Tf": 0.5, "Kd": 2.0, "Ki": 0.25, "Kv": 2.0}}]
        })";

        const auto system = makeSystem(CASE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        using Variables = EMT::MmcControlInternalVariables;
        using Inputs    = EMT::MmcControlSignalInputs;

        auto& control                              = system->device("C1");
        control.y(Variables::df)[0]                = 0.25;
        control.y(Variables::ipcmd)[0]             = 0.5;
        control.y(Variables::iqcmd)[0]             = 0.25;
        system->input(control, Inputs::vt)[0]      = 1.0;
        system->input(control, Inputs::omega)[0]   = 60.0 * std::numbers::pi_v<RealT>;
        system->input(control, Inputs::pref)[0]    = 0.5;
        system->input(control, Inputs::qref)[0]    = 0.25;
        system->input(control, Inputs::vref)[0]    = 1.25;
        system->input(control, Inputs::support)[0] = 1.0;

        success *= system->tagDifferentiable() == 0;
        success *= control.tag() == controllerTags({Variables::df});
        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(control.getResidual(Variables::df), {0.5}, kTol);
        success *= rowsEqual(control.getResidual(Variables::ipcmd), {0.625}, kTol);
        success *= rowsEqual(control.getResidual(Variables::iqcmd), {0.5}, kTol);
        success *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, JACOBIAN_TOL);

        // The orders divide the powers by a voltage of a half
        auto state                       = nlohmann::json::parse(R"({"buses": {}, "devices": {"C1": {"vt": [0.5], "pref": [0.5], "qref": [0.25], "vref": [0.5], "support": [1.0], "ipcmd": [1.0], "iqcmd": [0.5]}}})");
        state["devices"]["C1"]["omega"]  = {120.0 * std::numbers::pi_v<RealT>};
        const auto rest                  = makeSystem(CASE, state);
        success                         *= rest && rest->evaluateResidual() == 0 && atRest<Variables>(rest->device("C1"), kTol);

        state["devices"]["C1"]["iqcmd"]  = {0.25};
        success                         *= failsInitialization(CASE, state);

        return success.report(__func__);
      }
    };
  } // namespace Testing
} // namespace GridKit
