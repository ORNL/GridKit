/**
 * @file ControllerSystemTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Machine and plant controls connected through EMT signals.
 */

#pragma once

#include <cmath>
#include <numbers>
#include <span>

#include <nlohmann/json.hpp>

#include "SystemCases.hpp"

namespace GridKit
{
  namespace Testing
  {
    class ControllerSystemTests : private SystemCases
    {
    public:
      /// A machine reads its field voltage and mechanical power from an exciter and a governor, and the exciter the voltage of a Pmu
      TestOutcome machineControls()
      {
        TestStatus success = true;

        const auto system = makeSystem(controlledMachine().dump().c_str());

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        auto v                                              = system->bus("1").y(EMT::BusInternalVariables::v);
        v[1]                                                = 1.0;
        v[2]                                                = -1.0;
        auto& machine                                       = system->device("M1");
        machine.y(EMT::MachineInternalVariables::omega)[0]  = 1.0;
        machine.y(EMT::MachineInternalVariables::psid)[0]   = 0.9;
        machine.y(EMT::MachineInternalVariables::psiq)[0]   = -1.5;
        machine.y(EMT::MachineInternalVariables::psifd)[0]  = 1.4;
        machine.y(EMT::MachineInternalVariables::psi1d)[0]  = 0.96;
        machine.y(EMT::MachineInternalVariables::psi1q)[0]  = -1.5;
        machine.y(EMT::MachineInternalVariables::psi2q)[0]  = -1.7125;
        machine.y(EMT::MachineInternalVariables::psiad)[0]  = 1.0;
        machine.y(EMT::MachineInternalVariables::psiaq)[0]  = -1.3;
        auto& governor                                      = system->device("GOV");
        governor.y(EMT::Tgov1InternalVariables::ptx)[0]     = 0.5;
        governor.y(EMT::Tgov1InternalVariables::pv)[0]      = 0.5;
        governor.y(EMT::Tgov1InternalVariables::pm)[0]      = 0.5;
        auto& exciter                                       = system->device("EX");
        exciter.y(EMT::SexsPtiInternalVariables::efd)[0]    = 2.0;
        system->input(exciter, EMT::SexsPtiInputs::vref)[0] = 1.5;
        auto& pmu                                           = system->device("PMU");
        pmu.y(EMT::PmuInternalVariables::vms)[0]            = 2.0;

        // Three bus voltages, eleven machine, three governor, three exciter, three Pmu and two Pll variables, eight
        // constant inputs, and the signal of `vrms`
        constexpr IdxT SIGNAL  = 33;
        success               *= system->size() == 34;

        // Mechanical power of 0.5 on the system base is 1 on the machine rating. The field voltage is 2.
        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(system->device("M1").getResidual(EMT::MachineInternalVariables::omega), {-0.34});
        success *= rowsEqual(system->device("M1").getResidual(EMT::MachineInternalVariables::psifd), {-0.1});
        const std::span<const RealT> signal{system->getResidual().getData() + SIGNAL, 1};
        success *= rowsEqual(signal, {std::numbers::sqrt2_v<RealT>});
        success *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, MACHINE_TOL);

        return success.report(__func__);
      }

      /// Machine at synchronous speed on an open bus, whose exciter rests at the field voltage of an air-gap flux of 0.5
      TestOutcome sinusoidalMachineControls()
      {
        TestStatus success = true;

        const RealT PEAK = std::sqrt(TWO<RealT> / THREE<RealT>);

        // The bus voltage of 0.5 leads the angle of the machine by a quarter cycle, and the governor rests at no load
        auto state                       = nlohmann::json::parse(R"({
          "frequency": 60.0,
          "devices": {
            "M1": {"theta": [0.0], "omega": [1.0], "pm": [0.0], "efd": [0.5], "i": [0.0, 0.0, 0.0],
                   "id": [0.0], "iq": [0.0], "i0": [0.0], "ifd": [0.5], "i1d": [0.0], "i1q": [0.0], "i2q": [0.0], "te": [0.0]},
            "GOV": {"omega": [1.0], "pref": [0.0], "pm": [0.0]},
            "EX": {"vt": [0.5], "vref": [0.5625], "vs": [0.0], "vuel": [0.0], "voel": [0.0], "efd": [0.5]},
            "PMU": {"i": [0.0, 0.0, 0.0], "vrms": [0.5], "p": [0.0], "q": [0.0], "omega": [376.99111843077515]}}
        })");
        state["buses"]["1"]["v"]         = balanced(0.0, 0.5 * PEAK);
        state["devices"]["PMU"]["v"]     = state["buses"]["1"]["v"];
        state["devices"]["PMU"]["theta"] = {HALF<RealT> * std::numbers::pi_v<RealT>};

        const auto system = makeSystem(controlledMachine().dump().c_str(), state);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        auto& pmu = system->device<EMT::Pmu<RealT, IdxT>>("PMU");

        // The state is the steady state of the case
        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(system->bus("1").getResidual(EMT::BusInternalVariables::v), {0.0, 0.0, 0.0}, SINUSOID_TOL);
        success *= atRest<EMT::MachineInternalVariables>(system->device("M1"), SINUSOID_TOL);
        success *= atRest<EMT::Tgov1InternalVariables>(system->device("GOV"));
        success *= atRest<EMT::SexsPtiInternalVariables>(system->device("EX"), SINUSOID_TOL);
        success *= atRest<EMT::PllInternalVariables>(pmu.submodel(EMT::PmuSubmodels::pll), std::numeric_limits<RealT>::epsilon() * TWO<RealT> * std::numbers::pi_v<RealT> * 60.0);

        // The mean-square voltage rests at 6.7e-15 from the rounding of the sum over the phases
        constexpr RealT MEAN_TOL = 1.0e-14;

        success *= atRest<EMT::PmuInternalVariables>(pmu, MEAN_TOL);

        return success.report(__func__);
      }

      /// Regca feeding a resistor at a terminal voltage of 0.75, with its commands from a Reecb whose references a Repca gives
      TestOutcome sinusoidalPlantControls()
      {
        TestStatus success = true;

        const RealT PEAK = std::sqrt(TWO<RealT> / THREE<RealT>);

        // The three devices have a rating of 2 on the system base. The Pmu measures the bus and the current of the Regca
        auto data                    = nlohmann::json::parse(REGCA_CASE);
        data["devices"][0]["inputs"] = {{"vt", "PMU.vrms"}, {"theta", "PMU.theta"}, {"ipcmd", "REEC.ipcmd"}, {"iqcmd", "REEC.iqcmd"}};
        data["devices"].push_back(nlohmann::json::parse(
            R"({"class": "LoadRLC", "id": "LD1", "buses": {"bus": 1}, "params": {"N": 3, "R": [3000.0, 3000.0, 3000.0]}})"));
        data["devices"].push_back(nlohmann::json::parse(
            R"({"class": "Pmu", "id": "PMU", "inputs": {"v": 1, "i": "GEN.i"}, "params": {"pll": {"Kp": 0.5, "Ki": 0.25}}})"));
        data["devices"].push_back(nlohmann::json::parse(
            R"({"class": "Reecb", "id": "REEC",
                "inputs": {"vt": "PMU.vrms", "p": "PMU.p", "q": "PMU.q", "qext": "PLANT.qext", "pref": "PLANT.pext"},
                "params": {"V": 1000.0, "mva": 0.002, "Vref0": 0.75, "Vdip": 0.5, "Imax": 1.0}})"));
        data["devices"].push_back(nlohmann::json::parse(
            R"({"class": "Repca", "id": "PLANT",
                "inputs": {"v": "PMU.vrms", "p": "PMU.p", "q": "PMU.q", "omega": "PMU.omega"},
                "params": {"V": 1000.0, "mva": 0.002, "VcompFlag": false, "Freqflag": true, "Vfrz": 0.5}})"));

        // The resistor takes 187.5 W, 0.09375 of the rating. The plant orders 0.1875 of it, which the ceiling of the
        // Regca limits to an active current of 0.25 on the system base
        auto state                   = nlohmann::json::parse(R"({
          "frequency": 60.0,
          "devices": {
            "GEN": {"vt": [750.0], "theta": [0.0], "ipcmd": [0.5], "iqcmd": [0.0]},
            "PMU": {"p": [187.5], "q": [0.0], "vrms": [750.0], "theta": [0.0], "omega": [376.99111843077515]},
            "REEC": {"vt": [750.0], "p": [187.5], "q": [0.0], "qext": [0.0], "pfaref": [0.0], "pref": [0.375],
                     "ipcmd": [0.5], "iqcmd": [0.0]},
            "PLANT": {"v": [750.0], "p": [187.5], "q": [0.0], "omega": [376.99111843077515], "vref": [0.75],
                      "pref": [0.1875], "qref": [0.0], "freqref": [1.0], "pext": [0.375], "qext": [0.0]}}
        })");
        state["buses"]["1"]["v"]     = balanced(750.0 * PEAK, 0.0);
        state["devices"]["GEN"]["i"] = balanced(0.25 * PEAK, 0.0);
        state["devices"]["PMU"]["v"] = state["buses"]["1"]["v"];
        state["devices"]["PMU"]["i"] = state["devices"]["GEN"]["i"];
        state["devices"]["LD1"]["i"] = balanced(-0.25 * PEAK, 0.0);

        const auto system                 = makeSystem(data.dump().c_str(), state);
        state["devices"]["GEN"]["ipcmd"]  = {0.75};
        success                          *= failsInitialization(data.dump().c_str(), state);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        using Variables = EMT::ReecbInternalVariables;

        auto& control = system->device("REEC");
        auto& pmu     = system->device<EMT::Pmu<RealT, IdxT>>("PMU");

        // The state is the steady state of the case
        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(system->bus("1").getResidual(EMT::BusInternalVariables::v), {0.0, 0.0, 0.0}, SINUSOID_TOL);
        success *= atRest<EMT::RegcaInternalVariables>(system->device("GEN"), SINUSOID_TOL);
        success *= atRest<Variables>(control);
        success *= atRest<EMT::RepcaInternalVariables>(system->device("PLANT"));
        success *= atRest<EMT::PllInternalVariables>(pmu.submodel(EMT::PmuSubmodels::pll), std::numeric_limits<RealT>::epsilon() * TWO<RealT> * std::numbers::pi_v<RealT> * 60.0);

        // The means rest at the rounding of the sums over the phases: 1.4e-8 for a mean-square voltage of 562500,
        // and 1.2e-13 for the powers
        constexpr RealT SQUARE_TOL = 1.0e-7;
        constexpr RealT POWER_TOL  = 1.0e-12;

        success *= isEqual(pmu.getResidual(EMT::PmuInternalVariables::vms)[0], 0.0, SQUARE_TOL);
        success *= isEqual(pmu.getResidual(EMT::PmuInternalVariables::p)[0], 0.0, POWER_TOL);
        success *= isEqual(pmu.getResidual(EMT::PmuInternalVariables::q)[0], 0.0, POWER_TOL);

        return success.report(__func__);
      }

    private:
      /// `MACHINE_CASE` with a governor on the speed, an exciter on the voltage of a Pmu, and their outputs as its inputs
      static nlohmann::json controlledMachine()
      {
        auto data                    = nlohmann::json::parse(MACHINE_CASE);
        data["devices"][0]["inputs"] = {{"efd", "EX.efd"}, {"pm", "GOV.pm"}};
        data["devices"].push_back(nlohmann::json::parse(
            R"({"class": "Tgov1", "id": "GOV", "inputs": {"omega": "M1.omega"}, "params": {"Trate": 1.0e-6}})"));
        data["devices"].push_back(nlohmann::json::parse(
            R"({"class": "SexsPti", "id": "EX", "inputs": {"vt": "PMU.vrms"},
                "params": {"V": 1.0, "K": 8.0, "Ta": 1.0, "Tb": 2.0, "Te": 0.5, "Efdmin": -4.0, "Efdmax": 4.0}})"));
        data["devices"].push_back(nlohmann::json::parse(
            R"({"class": "Pmu", "id": "PMU", "inputs": {"v": 1}, "params": {"pll": {"Kp": 0.5, "Ki": 0.25}}})"));
        return data;
      }
    };
  } // namespace Testing
} // namespace GridKit
