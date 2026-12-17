/**
 * @file MachineTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Residuals, outputs and steady state of the EMT synchronous machine.
 */

#pragma once

#include <cmath>
#include <initializer_list>
#include <numbers>
#include <span>
#include <vector>

#include <nlohmann/json.hpp>

#include "SystemCases.hpp"

namespace GridKit
{
  namespace Testing
  {
    class MachineTests : private SystemCases
    {
      using MachineT = EMT::Machine<RealT, IdxT>;

    public:
      /// Machine of unit ratings at angle zero and synchronous speed on a dead bus, saturated on both axes
      TestOutcome residual()
      {
        TestStatus success = true;

        const auto system = makeSystem(CASE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        setVariables(*system);

        const RealT OMEGA_BASE = TWO<RealT> * std::numbers::pi_v<RealT> * 60.0;
        const RealT PEAK       = std::sqrt(TWO<RealT> / THREE<RealT>);
        const RealT QUADRATURE = 0.2 * std::numbers::sqrt3_v<RealT>;

        using Variables = EMT::MachineInternalVariables;
        using Outputs   = EMT::MachineOutputs;

        auto& machine = system->device<MachineT>("M1");

        // The saturation function of an axis is (|psia| - 0.8)^2, so the magnetizing inductances are divided by
        // 1.04 at air-gap flux 1.0 in d and by 1.25 at -1.3 in q.
        // The air-gap fluxes are then 2 (0.9 + 1.4 + 0.96) / 6.52 = 1.0 and -2 (1.5 + 1.5 + 1.7125) / 7.25 = -1.3.
        // The field current on the exciter base is Lmd (1.4 - 1.0) / Llfd = 1.6.
        success *= system->size() == 16;
        success *= system->tagDifferentiable() == 0;
        success *= machine.tag() == std::vector<bool>{true, true, true, true, true, true, true, true, true, false, false};
        success *= machine.evaluateOutputs() == 0;
        success *= rowsEqual(machine.getOutput(Outputs::id), {0.1});
        success *= rowsEqual(machine.getOutput(Outputs::iq), {0.2});
        success *= rowsEqual(machine.getOutput(Outputs::i0), {0.0});
        success *= rowsEqual(machine.getOutput(Outputs::ifd), {1.6});
        success *= rowsEqual(machine.getOutput(Outputs::i1d), {-0.04});
        success *= rowsEqual(machine.getOutput(Outputs::i1q), {-0.2});
        success *= rowsEqual(machine.getOutput(Outputs::i2q), {-0.4125});
        success *= rowsEqual(machine.getOutput(Outputs::te), {0.33});
        success *= rowsEqual(machine.getOutput(Outputs::i), {0.2 * PEAK, (-0.1 + QUADRATURE) * PEAK, (-0.1 - QUADRATURE) * PEAK});

        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(system->bus("1").getResidual(EMT::BusInternalVariables::v),
                             {0.2 * PEAK, (-0.1 + QUADRATURE) * PEAK, (-0.1 - QUADRATURE) * PEAK});
        success *= rowsEqual(machine.getResidual(Variables::theta), {-OMEGA_BASE});
        success *= rowsEqual(machine.getResidual(Variables::omega), {-0.34});
        success *= rowsEqual(machine.getResidual(Variables::psid), {1.5});
        success *= rowsEqual(machine.getResidual(Variables::psiq), {0.9});
        success *= rowsEqual(machine.getResidual(Variables::psi0), {0.0});
        success *= rowsEqual(machine.getResidual(Variables::psifd), {-0.1});
        success *= rowsEqual(machine.getResidual(Variables::psi1d), {-0.08});
        success *= rowsEqual(machine.getResidual(Variables::psi1q), {-0.4});
        success *= rowsEqual(machine.getResidual(Variables::psi2q), {-0.825});
        success *= rowsEqual(machine.getResidual(Variables::psiad), {0.0});
        success *= rowsEqual(machine.getResidual(Variables::psiaq), {0.0});
        success *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, MACHINE_TOL);

        return success.report(__func__);
      }

      /// Machine at synchronous speed on an open bus, with air-gap flux 0.5 on the d axis
      TestOutcome sinusoidalState()
      {
        TestStatus success = true;

        const RealT PEAK = std::sqrt(TWO<RealT> / THREE<RealT>);

        // The bus voltage is the speed voltage of the d-axis flux, on the q axis.
        // The field current 0.25 magnetizes the d axis, and the angle advances at the frequency.
        auto state               = nlohmann::json::parse(R"({
          "frequency": 60.0,
          "devices": {"M1": {"theta": [0.0], "omega": [1.0], "efd": [0.5], "pm": [0.0],
                             "i": [0.0, 0.0, 0.0], "id": [0.0], "iq": [0.0], "i0": [0.0], "ifd": [0.5],
                             "i1d": [0.0], "i1q": [0.0], "i2q": [0.0], "te": [0.0]}}
        })");
        state["buses"]["1"]["v"] = balanced(0.0, 0.5 * PEAK);

        const auto system              = makeSystem(CASE, state);
        state["devices"]["M1"]["ifd"]  = {0.25};
        success                       *= failsInitialization(CASE, state);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        const RealT OMEGA_BASE = TWO<RealT> * std::numbers::pi_v<RealT> * 60.0;

        using Variables = EMT::MachineInternalVariables;

        auto& machine = system->device<MachineT>("M1");

        // The state is the steady state of the case
        success *= rowsEqual(machine.yp(Variables::theta), {OMEGA_BASE});
        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(system->bus("1").getResidual(EMT::BusInternalVariables::v), {0.0, 0.0, 0.0}, SINUSOID_TOL);
        for (const auto variable : {Variables::theta, Variables::omega, Variables::psid, Variables::psiq, Variables::psi0, Variables::psifd, Variables::psi1d, Variables::psi1q, Variables::psi2q, Variables::psiad, Variables::psiaq})
        {
          success *= rowsEqual(machine.getResidual(variable), {0.0}, SINUSOID_TOL);
        }

        return success.report(__func__);
      }

      /// The iron-loss resistance of a machine draws the bus voltage over it from the stator currents
      TestOutcome ironLoss()
      {
        TestStatus success = true;

        auto data                           = nlohmann::json::parse(CASE);
        data["devices"][0]["params"]["Rfe"] = 2.0;
        const auto system                   = makeSystem(data.dump().c_str());

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        setVariables(*system);
        auto v = system->bus("1").y(EMT::BusInternalVariables::v);
        v[0]   = 1.0;
        v[1] = v[2] = -0.5;

        const RealT PEAK       = std::sqrt(TWO<RealT> / THREE<RealT>);
        const RealT QUADRATURE = 0.2 * std::numbers::sqrt3_v<RealT>;

        // The conductance of a phase is S / (Rfe V^2) = 0.5 S
        const std::initializer_list<RealT> current{
            0.2 * PEAK - 0.5, (-0.1 + QUADRATURE) * PEAK + 0.25, (-0.1 - QUADRATURE) * PEAK + 0.25};
        auto& machine  = system->device<MachineT>("M1");
        success       *= machine.evaluateOutputs() == 0;
        success       *= rowsEqual(machine.getOutput(EMT::MachineOutputs::i), current);
        success       *= system->evaluateResidual() == 0;
        success       *= rowsEqual(system->bus("1").getResidual(EMT::BusInternalVariables::v), current);
        success       *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, MACHINE_TOL);

        return success.report(__func__);
      }

      /// A Pll reads the bus currents of a machine, an output, through the signal that follows it
      TestOutcome currentReference()
      {
        TestStatus success = true;

        auto read = nlohmann::json::parse(CASE);
        read["devices"].push_back(nlohmann::json::parse(
            R"({"class": "Pll", "id": "PLL1", "inputs": {"v": "M1.i"}, "params": {"Kp": 0.5, "Ki": 0.25}})"));
        const auto system = makeSystem(read.dump().c_str());

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        setVariables(*system);

        constexpr RealT REL_TOL = 1.0e-3;

        const RealT PEAK       = std::sqrt(TWO<RealT> / THREE<RealT>);
        const RealT QUADRATURE = 0.2 * std::numbers::sqrt3_v<RealT>;

        // Three bus voltages, eleven machine and two Pll variables, the two inputs that the case leaves out, and the three signals of `i`.
        // The other outputs of the machine add no variable.
        constexpr IdxT SIGNAL  = 18;
        success               *= system->size() == 21;

        // The signals start at zero, so their residuals are the bus currents
        success *= system->evaluateResidual() == 0;
        const std::span<const RealT> signal{system->getResidual().getData() + SIGNAL, 3};
        success *= rowsEqual(signal, {0.2 * PEAK, (-0.1 + QUADRATURE) * PEAK, (-0.1 - QUADRATURE) * PEAK});
        success *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, MACHINE_TOL);

        // The current base for this signal is 2 VA / 1 V.
        success *= system->setAbsoluteTolerance(REL_TOL) == 0;
        const std::span<const RealT> tol{system->absoluteTolerance().getData() + SIGNAL, 3};
        success *= rowsEqual(tol, {2.0 * REL_TOL, 2.0 * REL_TOL, 2.0 * REL_TOL});

        // An input fits the output it reads
        read["devices"][1]["inputs"]["v"]  = "M1.te";
        success                           *= rejected(read.dump().c_str());

        return success.report(__func__);
      }

    private:
      /// Machine of unit ratings on a three-phase bus, with its field voltage and mechanical power left out
      static constexpr const char* CASE = R"({
        "params": {"freq_base": 60.0, "va_base": 2.0},
        "buses": [{"number": 1, "class": "Bus", "params": {"N": 3, "kv": 0.001}}],
        "devices": [{"class": "Machine", "id": "M1", "buses": {"bus": 1},
                     "params": {"S": 1.0, "V": 1.0, "f": 60.0, "H": 2.0, "Ll": 0.5, "Lmd": 2.0, "Lmq": 1.0,
                                "Rfd": 0.5, "Llfd": 0.5, "R1d": 1.0, "Ll1d": 0.5, "R1q": 1.0, "Ll1q": 0.5,
                                "R2q": 1.0, "Ll2q": 0.5, "S10": 0.04, "S12": 0.16}}]
      })";

      /// Angle zero and synchronous speed on a dead bus, with stator currents 0.2 and 0.4 in d and q
      static void setVariables(SystemT& system)
      {
        auto& machine                                      = system.device<MachineT>("M1");
        machine.y(EMT::MachineInternalVariables::omega)[0] = 1.0;
        machine.y(EMT::MachineInternalVariables::psid)[0]  = 0.9;
        machine.y(EMT::MachineInternalVariables::psiq)[0]  = -1.5;
        machine.y(EMT::MachineInternalVariables::psifd)[0] = 1.4;
        machine.y(EMT::MachineInternalVariables::psi1d)[0] = 0.96;
        machine.y(EMT::MachineInternalVariables::psi1q)[0] = -1.5;
        machine.y(EMT::MachineInternalVariables::psi2q)[0] = -1.7125;
        machine.y(EMT::MachineInternalVariables::psiad)[0] = 1.0;
        machine.y(EMT::MachineInternalVariables::psiaq)[0] = -1.3;
        system.input(machine, EMT::MachineInputs::efd)[0]  = 2.0;
        system.input(machine, EMT::MachineInputs::pm)[0]   = 0.5;
      }

      /// The frequency base of a machine raises the round-off of the difference, which passes at 1e-8 and not at 1e-9
      static constexpr RealT MACHINE_TOL = 1.0e-8;
    };
  } // namespace Testing
} // namespace GridKit
