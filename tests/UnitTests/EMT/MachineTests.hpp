/**
 * @file MachineTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Residuals, monitors and steady state of the EMT synchronous machine.
 */

#pragma once

#include <cmath>
#include <numbers>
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
      using RegcaT   = EMT::Regca<RealT, IdxT>;

    public:
      /// Machine of unit ratings at angle zero and synchronous speed on a dead bus, saturated on both axes
      TestOutcome residual()
      {
        TestStatus success = true;

        const auto system = makeSystem(MACHINE_CASE);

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
        using Monitors  = EMT::MachineMonitorableVariables;

        auto& machine = system->device<MachineT>("M1");

        // The saturation function of an axis is (|psia| - 0.8)^2, so the magnetizing inductances are divided by
        // 1.04 at air-gap flux 1.0 in d and by 1.25 at -1.3 in q.
        // The air-gap fluxes are then 2 (0.9 + 1.4 + 0.96) / 6.52 = 1.0 and -2 (1.5 + 1.5 + 1.7125) / 7.25 = -1.3.
        // The field current on the exciter base is Lmd (1.4 - 1.0) / Llfd = 1.6. The rating is half the system base, and so
        // are the stator and damper currents and the torque.
        success *= system->size() == 18;
        success *= system->tagDifferentiable() == 0;
        success *= machine.tag() == std::vector<bool>{true, true, true, true, true, true, true, true, true, false, false, false, false, false, false};
        success *= isEqual(machine.monitored(Monitors::id).value(0), 0.1);
        success *= isEqual(machine.monitored(Monitors::iq).value(0), 0.2);
        success *= isEqual(machine.monitored(Monitors::i0).value(0), 0.0);
        success *= isEqual(machine.monitored(Monitors::ifd).value(0), -1.5);
        success *= isEqual(machine.monitored(Monitors::i1d).value(0), -0.04);
        success *= isEqual(machine.monitored(Monitors::i1q).value(0), -0.2);
        success *= isEqual(machine.monitored(Monitors::i2q).value(0), -0.4125);
        success *= isEqual(machine.monitored(Monitors::te).value(0), 0.33);
        success *= isEqual(machine.monitored(Monitors::i).value(2), 0.75);

        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(system->bus("1").getResidual(EMT::BusInternalVariables::v), {0.5, -0.25, 0.75});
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
        success *= rowsEqual(machine.getResidual(Variables::ifd), {3.1});
        success *= rowsEqual(machine.getResidual(Variables::i),
                             {0.2 * PEAK - 0.5, (-0.1 + QUADRATURE) * PEAK + 0.25, (-0.1 - QUADRATURE) * PEAK - 0.75});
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
                             "i": [0.0, 0.0, 0.0], "ifd": [0.5]}}
        })");
        state["buses"]["1"]["v"] = balanced(0.0, 0.5 * PEAK);

        const auto system              = makeSystem(MACHINE_CASE, state);
        state["devices"]["M1"]["ifd"]  = {0.25};
        success                       *= failsInitialization(MACHINE_CASE, state);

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
        success *= atRest<Variables>(machine, SINUSOID_TOL);

        return success.report(__func__);
      }

      /// The iron-loss resistance of a machine draws the bus voltage over it from the stator currents
      TestOutcome ironLoss()
      {
        TestStatus success = true;

        auto data                           = nlohmann::json::parse(MACHINE_CASE);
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
        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(system->device<MachineT>("M1").getResidual(EMT::MachineInternalVariables::i),
                             {0.2 * PEAK - 1.0, (-0.1 + QUADRATURE) * PEAK + 0.5, (-0.1 - QUADRATURE) * PEAK - 0.5});
        success *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, MACHINE_TOL);

        return success.report(__func__);
      }

      /// Currents at angle 0.5 with a zero-sequence flux linkage, less the iron-loss currents of an unbalanced voltage
      TestOutcome currents()
      {
        TestStatus success = true;

        auto data                           = nlohmann::json::parse(MACHINE_CASE);
        data["devices"][0]["params"]["Rfe"] = 2.0;
        const auto system                   = makeSystem(data.dump().c_str());

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        using Variables = EMT::MachineInternalVariables;

        setVariables(*system);
        auto& machine                  = system->device<MachineT>("M1");
        machine.y(Variables::theta)[0] = 0.5;
        machine.y(Variables::psi0)[0]  = 0.25;
        auto v                         = system->bus("1").y(EMT::BusInternalVariables::v);
        v[0]                           = 1.0;
        v[1]                           = 0.5;
        v[2]                           = -0.25;

        // Currents 0.2, 0.4 and -0.5 in d, q and zero sequence, in per unit of the machine
        const RealT PEAK    = std::sqrt(TWO<RealT> / THREE<RealT>);
        const RealT SHIFT   = TWO<RealT> * std::numbers::pi_v<RealT> / THREE<RealT>;
        const auto  current = [&](RealT angle)
        {
          return PEAK * (0.2 * std::cos(angle) - 0.4 * std::sin(angle) - 0.5);
        };
        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(system->bus("1").getResidual(EMT::BusInternalVariables::v), {0.5, -0.25, 0.75});
        success *= rowsEqual(machine.getResidual(Variables::ifd), {3.1});
        success *= rowsEqual(machine.getResidual(Variables::i),
                             {current(0.5) - 0.5 - 0.5, current(0.5 - SHIFT) - 0.25 + 0.25, current(0.5 + SHIFT) + 0.125 - 0.75});
        success *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, MACHINE_TOL);

        return success.report(__func__);
      }

      /// Machine with iron losses at angle 0.5, which feeds a resistance from currents of 0.25 in d and q
      TestOutcome loadedState()
      {
        TestStatus success = true;

        const RealT PEAK = std::sqrt(TWO<RealT> / THREE<RealT>);
        const RealT C    = std::cos(0.5);
        const RealT S    = std::sin(0.5);

        // The voltage is 0.375 in d and q. The iron loss takes 0.1875 of the stator currents, and the load of 6 ohms the rest.
        // The torque is 0.1875 on the machine rating, which is half the system base.
        auto data                           = nlohmann::json::parse(MACHINE_CASE);
        data["devices"][0]["params"]["Rfe"] = 2.0;
        data["devices"].push_back(nlohmann::json::parse(
            R"({"class": "LoadZ", "id": "LD1", "ports": {"bus": 1},
                "params": {"N": 3, "Z": {"D": [[6.0, 0.0, 0.0], [0.0, 6.0, 0.0], [0.0, 0.0, 6.0]]}}})"));
        auto state                   = nlohmann::json::parse(R"({
          "frequency": 60.0,
          "devices": {"M1": {"theta": [0.5], "omega": [1.0], "efd": [1.0], "pm": [0.09375], "ifd": [1.0]}}
        })");
        state["buses"]["1"]["v"]     = balanced(0.375 * PEAK * (C - S), 0.375 * PEAK * (C + S));
        state["devices"]["M1"]["i"]  = balanced(0.0625 * PEAK * (C - S), 0.0625 * PEAK * (C + S));
        state["devices"]["LD1"]["i"] = balanced(-0.0625 * PEAK * (C - S), -0.0625 * PEAK * (C + S));

        const auto system = makeSystem(data.dump().c_str(), state);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        using Variables = EMT::MachineInternalVariables;

        auto& machine  = system->device<MachineT>("M1");
        success       *= rowsEqual(machine.y(Variables::psid), {0.375});
        success       *= rowsEqual(machine.y(Variables::psiq), {-0.375});
        success       *= rowsEqual(machine.y(Variables::psi0), {0.0});
        success       *= rowsEqual(machine.y(Variables::psifd), {0.75});
        success       *= rowsEqual(machine.y(Variables::psi1d), {0.5});
        success       *= rowsEqual(machine.y(Variables::psi1q), {-0.25});
        success       *= rowsEqual(machine.y(Variables::psi2q), {-0.25});
        success       *= rowsEqual(machine.y(Variables::psiad), {0.5});
        success       *= rowsEqual(machine.y(Variables::psiaq), {-0.25});

        // The state is the steady state of the case
        success *= system->evaluateResidual() == 0;
        success *= atRest<Variables>(machine, SINUSOID_TOL);

        // The voltage and the currents are at the speed of the machine, and the currents are balanced
        auto invalid                       = state;
        invalid["devices"]["M1"]["omega"]  = {2.0};
        success                           *= failsInitialization(data.dump().c_str(), invalid);
        invalid                            = state;
        invalid["devices"]["M1"]["i"][1]   = {0.0, 0.0};
        success                           *= failsInitialization(data.dump().c_str(), invalid);

        return success.report(__func__);
      }

      /// A Regca reads the field current of a machine as its active-current order
      TestOutcome signalOutputs()
      {
        TestStatus success = true;

        auto read      = nlohmann::json::parse(MACHINE_CASE);
        auto converter = nlohmann::json::parse(REGCA_CASE)["devices"][0];

        read["devices"][0]["ports"] = {{"bus", 1}, {"ifd", 1}, {"i", 2}};
        converter["ports"]          = {{"bus", 1}, {"ipcmd", 1}};
        read["devices"].push_back(converter);
        const auto system = makeSystem(read.dump().c_str());

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        setVariables(*system);
        auto& machine                                       = system->device<MachineT>("M1");
        machine.y(EMT::MachineInternalVariables::ifd)[0]    = 1.5;
        auto& regca                                         = system->device<RegcaT>("GEN");
        regca.y(EMT::RegcaInternalVariables::il)[0]         = 4.0;
        regca.y(EMT::RegcaInternalVariables::ip)[0]         = 0.5;
        system->input(regca, EMT::RegcaSignalInputs::vt)[0] = 2000.0;

        constexpr RealT REL_TOL = 1.0e-3;

        // Three bus voltages, fifteen machine and six Regca variables. A signal adds no variable.
        success *= system->size() == 24;

        // The ceiling passes the field current of 1.5, which the active current approaches with a time constant of 0.5
        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(regca.getResidual(EMT::RegcaInternalVariables::ip), {2.0});
        success *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, MACHINE_TOL);

        // The current base is 2 VA / 1 V
        success *= system->setAbsoluteTolerance(REL_TOL) == 0;
        success *= rowsEqual(machine.absoluteTolerance(EMT::MachineInternalVariables::theta), {REL_TOL});
        success *= rowsEqual(machine.absoluteTolerance(EMT::MachineInternalVariables::ifd), {REL_TOL});
        success *= rowsEqual(machine.absoluteTolerance(EMT::MachineInternalVariables::i), {2.0 * REL_TOL, 2.0 * REL_TOL, 2.0 * REL_TOL});

        // A signal input has the size of the output it reads
        read["devices"][1]["ports"]["ipcmd"]  = 2;
        success                              *= rejected(read.dump().c_str());

        return success.report(__func__);
      }

    private:
      /// Angle zero and synchronous speed on a dead bus, with stator currents 0.2 and 0.4 in d and q.
      /// The field current and the currents into the bus differ from those of the flux linkages.
      static void setVariables(SystemT& system)
      {
        auto& machine                                           = system.device<MachineT>("M1");
        machine.y(EMT::MachineInternalVariables::omega)[0]      = 1.0;
        machine.y(EMT::MachineInternalVariables::psid)[0]       = 0.9;
        machine.y(EMT::MachineInternalVariables::psiq)[0]       = -1.5;
        machine.y(EMT::MachineInternalVariables::psifd)[0]      = 1.4;
        machine.y(EMT::MachineInternalVariables::psi1d)[0]      = 0.96;
        machine.y(EMT::MachineInternalVariables::psi1q)[0]      = -1.5;
        machine.y(EMT::MachineInternalVariables::psi2q)[0]      = -1.7125;
        machine.y(EMT::MachineInternalVariables::psiad)[0]      = 1.0;
        machine.y(EMT::MachineInternalVariables::psiaq)[0]      = -1.3;
        machine.y(EMT::MachineInternalVariables::ifd)[0]        = -1.5;
        auto i                                                  = machine.y(EMT::MachineInternalVariables::i);
        i[0]                                                    = 0.5;
        i[1]                                                    = -0.25;
        i[2]                                                    = 0.75;
        system.input(machine, EMT::MachineSignalInputs::efd)[0] = 2.0;
        system.input(machine, EMT::MachineSignalInputs::pm)[0]  = 0.5;
      }
    };
  } // namespace Testing
} // namespace GridKit
