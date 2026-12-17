/**
 * @file SwitchTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Residuals, commands and steady state of the EMT switch.
 */

#pragma once

#include <array>

#include <nlohmann/json.hpp>

#include <GridKit/Model/EMT/ComponentImpl.hpp>

#include "SystemCases.hpp"

namespace GridKit
{
  namespace Testing
  {
    class SwitchTests : private SystemCases
    {
      using LoadZT  = EMT::LoadZ<RealT, IdxT>;
      using SwitchT = EMT::Switch<RealT, IdxT>;

    public:
      /// A closed switch joins the voltages of its single-phase buses
      TestOutcome closed()
      {
        TestStatus success = true;

        const auto system = makeSystem(CASE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        auto& contact                                       = system->device<SwitchT>("S1");
        system->bus("1").y(EMT::BusInternalVariables::v)[0] = 2.0;
        system->bus("2").y(EMT::BusInternalVariables::v)[0] = 1.0;
        contact.y(EMT::SwitchInternalVariables::i12)[0]     = 0.5;

        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(system->bus("1").getResidual(EMT::BusInternalVariables::v), {-0.5});
        success *= rowsEqual(system->bus("2").getResidual(EMT::BusInternalVariables::v), {0.5});
        success *= rowsEqual(contact.getResidual(EMT::SwitchInternalVariables::i12), {-1.0});
        success *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, kTol);

        return success.report(__func__);
      }

      /// An open switch blocks the current between its single-phase buses
      TestOutcome open()
      {
        TestStatus success = true;

        const auto system = makeSystem(CASE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        auto& contact                                       = system->device<SwitchT>("S1");
        system->bus("1").y(EMT::BusInternalVariables::v)[0] = 2.0;
        system->bus("2").y(EMT::BusInternalVariables::v)[0] = 1.0;
        contact.y(EMT::SwitchInternalVariables::i12)[0]     = 0.5;
        system->input(contact, EMT::SwitchInputs::open)[0]  = 1.0;

        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(system->bus("1").getResidual(EMT::BusInternalVariables::v), {-0.5});
        success *= rowsEqual(system->bus("2").getResidual(EMT::BusInternalVariables::v), {0.5});
        success *= rowsEqual(contact.getResidual(EMT::SwitchInternalVariables::i12), {0.5});
        success *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, kTol);

        return success.report(__func__);
      }

      /// Each phase opens at its own current zero, including a phase already at zero
      TestOutcome waitsForZero()
      {
        TestStatus success = true;

        auto phases = nlohmann::json::parse(CASE);
        for (auto& bus : phases["buses"])
        {
          bus["params"]["N"] = 3;
        }
        phases["devices"][0]["params"]["N"] = 3;
        const auto system                   = makeSystem(phases.dump().c_str());

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        auto& contact                                   = system->device<SwitchT>("S1");
        contact.y(EMT::SwitchInternalVariables::i12)[0] = -0.25;
        contact.y(EMT::SwitchInternalVariables::i12)[2] = 0.5;
        system->set(contact, EMT::SwitchInputs::open, {1.0, 1.0, 1.0});
        const auto           open = system->input(contact, EMT::SwitchInputs::open);
        std::array<RealT, 2> currents{};
        success *= rowsEqual(open, {0.0, 1.0, 0.0});
        success *= system->sizeRoots() == 2;
        success *= system->evaluateRoots(system->y().getData(), currents.data()) == 0;
        success *= rowsEqual(currents, {-0.25, 0.5});

        system->applyRoots({false, true});
        success *= rowsEqual(open, {0.0, 1.0, 1.0});
        success *= rowsEqual(contact.y(EMT::SwitchInternalVariables::i12), {-0.25, 0.0, 0.0});
        success *= system->sizeRoots() == 1;

        system->applyRoots({true});
        success *= rowsEqual(open, {1.0, 1.0, 1.0});
        success *= system->sizeRoots() == 0;

        return success.report(__func__);
      }

      /// Two switches take one command, a constant signal that the case declares after them, each at the zero of its own current
      TestOutcome sharedCommand()
      {
        TestStatus success = true;

        const auto system = makeSystem(COMMAND_CASE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        auto& first                                          = system->device<SwitchT>("S1");
        auto& second                                         = system->device<SwitchT>("S2");
        system->bus("1").y(EMT::BusInternalVariables::v)[0]  = 3.0;
        system->bus("2").y(EMT::BusInternalVariables::v)[0]  = 2.0;
        system->bus("3").y(EMT::BusInternalVariables::v)[0]  = 1.0;
        first.y(EMT::SwitchInternalVariables::i12)[0]        = 0.5;
        second.y(EMT::SwitchInternalVariables::i12)[0]       = 0.25;
        auto& command                                        = system->device<EMT::Signal<RealT, IdxT>>("K1");
        success                                             *= first.connectInput(EMT::SwitchInputs::open, command, {0}) != 0;
        command.y(EMT::SignalInternalVariables::s)[0]        = 0.5;
        success                                             *= throws<std::invalid_argument>([&]
                                                 { system->applyCommands(); });
        success                                             *= !system->set(command, {1.0});
        success                                             *= !system->applyCommands();
        const auto first_open                                = system->input(first, EMT::SwitchInputs::open);
        const auto second_open                               = system->input(second, EMT::SwitchInputs::open);

        // Three bus voltages, two switch currents, the command and the contact of each switch
        success *= system->size() == 8;

        // Both contacts carry current, so both wait
        std::array<RealT, 2> currents{};
        success *= rowsEqual(first_open, {0.0});
        success *= rowsEqual(second_open, {0.0});
        success *= system->sizeRoots() == 2;
        success *= system->evaluateRoots(system->y().getData(), currents.data()) == 0;
        success *= rowsEqual(currents, {0.5, 0.25});

        // The current of the second switch crosses zero first
        system->applyRoots({false, true});
        success *= rowsEqual(first_open, {0.0});
        success *= rowsEqual(second_open, {1.0});
        success *= rowsEqual(second.y(EMT::SwitchInternalVariables::i12), {0.0});
        success *= system->sizeRoots() == 1;

        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(first.getResidual(EMT::SwitchInternalVariables::i12), {-1.0});
        success *= rowsEqual(second.getResidual(EMT::SwitchInternalVariables::i12), {0.0});
        success *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, kTol);

        // The command returns to closed. The first contact stops waiting, and the second, which is open, closes at once
        command.y(EMT::SignalInternalVariables::s)[0]  = 0.0;
        success                                       *= system->applyCommands();
        success                                       *= rowsEqual(first_open, {0.0});
        success                                       *= rowsEqual(second_open, {0.0});
        success                                       *= system->sizeRoots() == 0;

        return success.report(__func__);
      }

      /// A command is a constant signal, and the initial positions agree with it
      TestOutcome invalidCommand()
      {
        TestStatus success = true;

        auto follows                                = nlohmann::json::parse(COMMAND_CASE);
        follows["devices"][2]["params"]["constant"] = false;

        auto voltage                            = nlohmann::json::parse(COMMAND_CASE);
        voltage["devices"][0]["inputs"]["open"] = "1.v";

        success                        *= rejected(follows.dump().c_str());
        success                        *= rejected(voltage.dump().c_str());
        auto       state                = nlohmann::json::parse(R"({
          "buses":{"1":{"v":[0.0]},"2":{"v":[0.0]},"3":{"v":[0.0]}},
          "devices":{"K1":{"s":[1.0]},"S1":{"open":[1.0],"i12":[0.0]},"S2":{"open":[1.0],"i12":[0.0]}}
        })");
        const auto system               = makeSystem(COMMAND_CASE, state);
        success                        *= system && system->sizeRoots() == 0;
        state["devices"]["S1"]["open"]  = {0.0};
        success                        *= failsInitialization(COMMAND_CASE, state);

        return success.report(__func__);
      }

      /// A closed switch between loads of impedance 4/s and 0.25 s carries their sinusoidal current, so a value written to `open` waits
      TestOutcome sinusoidalState()
      {
        TestStatus success = true;

        constexpr const char* SINUSOID_CASE = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 1, "kv": 1.0}},
                    {"number": 2, "class": "Bus", "params": {"N": 1, "kv": 1.0}}],
          "devices": [{"class": "LoadZ", "id": "C1", "buses": {"bus": 1},
                       "params": {"N": 1, "Z": {"poles": [[0.0, 0.0]], "residues": [[[[4.0, 0.0]]]]}}},
                      {"class": "Switch", "id": "S1", "buses": {"bus1": 1, "bus2": 2}, "params": {"N": 1}},
                      {"class": "LoadZ", "id": "LD1", "buses": {"bus": 2}, "params": {"N": 1, "Z": {"E": [[0.25]]}}}]
        })";

        // Current 1 + j from the load at bus 2, through the switch and into the load at bus 1
        auto state         = nlohmann::json::parse(R"({
          "buses": {"1": {"v": [[1.0, -1.0]]}, "2": {"v": [[1.0, -1.0]]}},
          "devices": {"C1": {"i": [[-1.0, -1.0]]},
                      "S1": {"i12": [[-1.0, -1.0]], "open": [0.0]},
                      "LD1": {"i": [[1.0, 1.0]]}}
        })");
        state["frequency"] = FREQUENCY;

        const auto system               = makeSystem(SINUSOID_CASE, state);
        state["devices"]["S1"]["open"]  = {1.0};
        success                        *= failsInitialization(SINUSOID_CASE, state);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        auto& contact     = system->device<SwitchT>("S1");
        auto& capacitance = system->device<LoadZT>("C1");
        auto& inductance  = system->device<LoadZT>("LD1");

        // The state is the steady state of the case
        success *= rowsEqual(contact.yp(EMT::SwitchInternalVariables::i12), {4.0});
        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(system->bus("1").getResidual(EMT::BusInternalVariables::v), {0.0});
        success *= rowsEqual(system->bus("2").getResidual(EMT::BusInternalVariables::v), {0.0});
        success *= rowsEqual(contact.getResidual(EMT::SwitchInternalVariables::i12), {0.0});
        success *= rowsEqual(capacitance.getResidual(EMT::LoadZInternalVariables::i), {0.0});
        success *= rowsEqual(capacitance.submodel(EMT::LoadZSubmodels::z).getResidual(EMT::VectorFitInternalVariables::w), {0.0});
        success *= rowsEqual(inductance.getResidual(EMT::LoadZInternalVariables::i), {0.0});

        system->set(contact, EMT::SwitchInputs::open, {1.0});
        success *= rowsEqual(system->input(contact, EMT::SwitchInputs::open), {0.0});
        success *= system->sizeRoots() == 1;

        return success.report(__func__);
      }

    private:
      /// Switch between two single-phase buses, with its command left out
      static constexpr const char* CASE = R"({
        "params": {"freq_base": 60.0, "va_base": 1.0e6},
        "buses": [{"number": 1, "class": "Bus", "params": {"N": 1, "kv": 1.0}},
                  {"number": 2, "class": "Bus", "params": {"N": 1, "kv": 1.0}}],
        "devices": [{"class": "Switch", "id": "S1", "buses": {"bus1": 1, "bus2": 2}, "params": {"N": 1}}]
      })";

      /// Switches in series between three single-phase buses, with one command
      static constexpr const char* COMMAND_CASE = R"({
        "params": {"freq_base": 60.0, "va_base": 1.0e6},
        "buses": [{"number": 1, "class": "Bus", "params": {"N": 1, "kv": 1.0}},
                  {"number": 2, "class": "Bus", "params": {"N": 1, "kv": 1.0}},
                  {"number": 3, "class": "Bus", "params": {"N": 1, "kv": 1.0}}],
        "devices": [{"class": "Switch", "id": "S1", "buses": {"bus1": 1, "bus2": 2}, "inputs": {"open": "K1.s"}, "params": {"N": 1}},
                    {"class": "Switch", "id": "S2", "buses": {"bus1": 2, "bus2": 3}, "inputs": {"open": "K1.s"}, "params": {"N": 1}},
                    {"class": "Signal", "id": "K1", "params": {"N": 1, "constant": true}}]
      })";
    };
  } // namespace Testing
} // namespace GridKit
