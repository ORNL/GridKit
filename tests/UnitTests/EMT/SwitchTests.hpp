/**
 * @file SwitchTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Residuals, commands and steady state of the EMT switch.
 */

#pragma once

#include <array>
#include <vector>

#include <nlohmann/json.hpp>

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

        // The tolerance of the current is on the base voltage of terminal 1
        success *= system->setAbsoluteTolerance(0.125) == 0;
        success *= rowsEqual(contact.absoluteTolerance(EMT::SwitchInternalVariables::i12), {125.0});
        success *= system->tagDifferentiable() == 0;
        success *= system->tag() == std::vector<bool>{false, false, false};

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

        auto& contact                                            = system->device<SwitchT>("S1");
        system->bus("1").y(EMT::BusInternalVariables::v)[0]      = 2.0;
        system->bus("2").y(EMT::BusInternalVariables::v)[0]      = 1.0;
        contact.y(EMT::SwitchInternalVariables::i12)[0]          = 0.5;
        system->input(contact, EMT::SwitchSignalInputs::open)[0] = 1.0;

        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(system->bus("1").getResidual(EMT::BusInternalVariables::v), {-0.5});
        success *= rowsEqual(system->bus("2").getResidual(EMT::BusInternalVariables::v), {0.5});
        success *= rowsEqual(contact.getResidual(EMT::SwitchInternalVariables::i12), {0.5});
        success *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, kTol);

        return success.report(__func__);
      }

      /// Each phase opens at its own current zero, including a phase already at zero, and closes at once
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
        const auto open                                 = system->input(contact, EMT::SwitchSignalInputs::open);

        // An invalid value on one phase leaves every phase as it is
        success *= throws<std::invalid_argument>([&]
                                                 { system->set(contact, EMT::SwitchSignalInputs::open, {1.0, 1.0, 0.5}); });
        success *= rowsEqual(open, {0.0, 0.0, 0.0});
        success *= system->sizeRoots() == 0;

        success *= !system->set(contact, EMT::SwitchSignalInputs::open, {1.0, 1.0, 1.0});
        std::array<RealT, 2> currents{};
        success *= rowsEqual(open, {0.0, 1.0, 0.0});
        success *= system->sizeRoots() == 2;
        success *= system->evaluateRoots(system->y().getData(), currents.data()) == 0;
        success *= rowsEqual(currents, {-0.25, 0.5});

        system->applyRoots({false, true});
        success *= rowsEqual(open, {0.0, 1.0, 1.0});
        success *= rowsEqual(contact.y(EMT::SwitchInternalVariables::i12), {-0.25, 0.0, 0.0});
        success *= system->sizeRoots() == 1;
        success *= system->evaluateRoots(system->y().getData(), currents.data()) == 0;
        success *= isEqual(currents[0], -0.25);

        system->applyRoots({true});
        success *= rowsEqual(open, {1.0, 1.0, 1.0});
        success *= rowsEqual(contact.y(EMT::SwitchInternalVariables::i12), {0.0, 0.0, 0.0});
        success *= system->sizeRoots() == 0;

        // The voltages of a phase that closes jump, so the state needs consistent initial conditions
        success *= system->set(contact, EMT::SwitchSignalInputs::open, {0.0, 1.0, 1.0});
        success *= rowsEqual(open, {0.0, 1.0, 1.0});
        success *= system->sizeRoots() == 0;

        return success.report(__func__);
      }

      /// Two switches in series told to open, each at the zero of its own current
      TestOutcome twoSwitches()
      {
        TestStatus success = true;

        constexpr const char* SERIES_CASE = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 1, "kv": 1.0}},
                    {"number": 2, "class": "Bus", "params": {"N": 1, "kv": 1.0}},
                    {"number": 3, "class": "Bus", "params": {"N": 1, "kv": 1.0}}],
          "devices": [{"class": "Switch", "id": "S1", "ports": {"bus1": 1, "bus2": 2}, "params": {"N": 1}},
                      {"class": "Switch", "id": "S2", "ports": {"bus1": 2, "bus2": 3}, "params": {"N": 1}}]
        })";

        const auto system = makeSystem(SERIES_CASE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        auto& first                                         = system->device<SwitchT>("S1");
        auto& second                                        = system->device<SwitchT>("S2");
        system->bus("1").y(EMT::BusInternalVariables::v)[0] = 3.0;
        system->bus("2").y(EMT::BusInternalVariables::v)[0] = 2.0;
        system->bus("3").y(EMT::BusInternalVariables::v)[0] = 1.0;
        first.y(EMT::SwitchInternalVariables::i12)[0]       = 0.5;
        second.y(EMT::SwitchInternalVariables::i12)[0]      = 0.25;
        const auto first_open                               = system->input(first, EMT::SwitchSignalInputs::open);
        const auto second_open                              = system->input(second, EMT::SwitchSignalInputs::open);

        // Three bus voltages and two switch currents. The commands are not variables
        success *= system->size() == 5;

        // Both phases carry current, so both wait
        std::array<RealT, 2> currents{};
        success *= !system->set(first, EMT::SwitchSignalInputs::open, {1.0});
        success *= !system->set(second, EMT::SwitchSignalInputs::open, {1.0});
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

        // The current of the first switch crosses zero
        system->applyRoots({true});
        success *= rowsEqual(first_open, {1.0});
        success *= rowsEqual(first.y(EMT::SwitchInternalVariables::i12), {0.0});
        success *= system->sizeRoots() == 0;

        return success.report(__func__);
      }

      /// A waiting switch told to close stays closed
      TestOutcome cancelsWaiting()
      {
        TestStatus success = true;

        const auto system = makeSystem(CASE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        auto& contact                                   = system->device<SwitchT>("S1");
        contact.y(EMT::SwitchInternalVariables::i12)[0] = 0.5;
        const auto open                                 = system->input(contact, EMT::SwitchSignalInputs::open);

        // A second request to open does not wait twice
        success *= !system->set(contact, EMT::SwitchSignalInputs::open, {1.0});
        success *= !system->set(contact, EMT::SwitchSignalInputs::open, {1.0});
        success *= rowsEqual(open, {0.0});
        success *= system->sizeRoots() == 1;

        success *= !system->set(contact, EMT::SwitchSignalInputs::open, {0.0});
        success *= rowsEqual(open, {0.0});
        success *= rowsEqual(contact.y(EMT::SwitchInternalVariables::i12), {0.5});
        success *= system->sizeRoots() == 0;

        return success.report(__func__);
      }

      /// A command is a system input with one entry of 0 or 1 per phase
      TestOutcome invalidCommand()
      {
        TestStatus success = true;

        // The current of the load is a signal of the size of the command
        auto connected                    = nlohmann::json::parse(LOADS_CASE);
        connected["devices"][0]["ports"]  = {{"bus", 1}, {"i", 8}};
        success                          *= makeSystem(connected.dump().c_str()) != nullptr;

        connected["devices"][1]["ports"]["open"]  = 8;
        success                                  *= rejected(connected.dump().c_str());

        const auto system = makeSystem(CASE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        auto&      contact = system->device<SwitchT>("S1");
        const auto open    = system->input(contact, EMT::SwitchSignalInputs::open);
        for (const auto& values : std::vector<std::vector<RealT>>{{0.5}, {-1.0}, {2.0}, {}, {1.0, 1.0}})
        {
          success *= throws<std::invalid_argument>([&]
                                                   { system->set(contact, EMT::SwitchSignalInputs::open, values); });
          success *= rowsEqual(open, {0.0});
          success *= system->sizeRoots() == 0;
        }

        return success.report(__func__);
      }

      /// A closed switch between loads of impedance 4/s and 0.25 s carries their sinusoidal current, so a value written to `open` waits
      TestOutcome sinusoidalState()
      {
        TestStatus success = true;

        // Current 1 + j from the load at bus 2, through the switch and into the load at bus 1
        auto state         = nlohmann::json::parse(R"({
          "buses": {"1": {"v": [[1.0, -1.0]]}, "2": {"v": [[1.0, -1.0]]}},
          "devices": {"C1": {"i": [[-1.0, -1.0]]},
                      "S1": {"i12": [[-1.0, -1.0]], "open": [0.0]},
                      "LD1": {"i": [[1.0, 1.0]]}}
        })");
        state["frequency"] = FREQUENCY;

        const auto system               = makeSystem(LOADS_CASE, state);
        state["devices"]["S1"]["open"]  = {1.0};
        success                        *= failsInitialization(LOADS_CASE, state);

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
        success *= rowsEqual(capacitance.getResidual(EMT::LoadZInternalVariables::z), {0.0});
        success *= rowsEqual(inductance.getResidual(EMT::LoadZInternalVariables::i), {0.0});

        success *= !system->set(contact, EMT::SwitchSignalInputs::open, {1.0});
        success *= rowsEqual(system->input(contact, EMT::SwitchSignalInputs::open), {0.0});
        success *= system->sizeRoots() == 1;

        // The state restores the command and nothing waits
        success *= system->initialize() == 0;
        success *= system->sizeRoots() == 0;

        return success.report(__func__);
      }

      /// States whose residual is zero at the initial time, and whose switch is not at rest
      TestOutcome inconsistentState()
      {
        TestStatus success = true;

        // The current -j is zero at the initial time
        auto state         = nlohmann::json::parse(R"({
          "buses": {"1": {"v": [[1.0, 0.0]]}, "2": {"v": [[1.0, 0.0]]}},
          "devices": {"C1": {"i": [[0.0, -1.0]]},
                      "S1": {"i12": [[0.0, -1.0]], "open": [0.0]},
                      "LD1": {"i": [[0.0, 1.0]]}}
        })");
        state["frequency"] = FREQUENCY;

        success                        *= makeSystem(LOADS_CASE, state) != nullptr;
        state["devices"]["S1"]["open"]  = {1.0};
        success                        *= failsInitialization(LOADS_CASE, state);
        state["devices"]["S1"]["open"]  = {0.5};
        success                        *= failsInitialization(LOADS_CASE, state);
        state["devices"]["S1"]["open"]  = {0.0, 0.0};
        success                        *= rejectedState(LOADS_CASE, state);

        // At 2 rad/s the voltages 2j and 0.5j of the loads differ, and both are zero at the initial time
        auto apart         = nlohmann::json::parse(R"({
          "buses": {"1": {"v": [[0.0, 2.0]]}, "2": {"v": [[0.0, 0.5]]}},
          "devices": {"C1": {"i": [[1.0, 0.0]]},
                      "S1": {"i12": [[1.0, 0.0]], "open": [0.0]},
                      "LD1": {"i": [[-1.0, 0.0]]}}
        })");
        apart["frequency"] = HALF<RealT> * FREQUENCY;

        success *= failsInitialization(LOADS_CASE, apart);

        return success.report(__func__);
      }

    private:
      /// Switch between two single-phase buses
      static constexpr const char* CASE = R"({
        "params": {"freq_base": 60.0, "va_base": 1.0e6},
        "buses": [{"number": 1, "class": "Bus", "params": {"N": 1, "kv": 1.0}},
                  {"number": 2, "class": "Bus", "params": {"N": 1, "kv": 2.0}}],
        "devices": [{"class": "Switch", "id": "S1", "ports": {"bus1": 1, "bus2": 2}, "params": {"N": 1}}]
      })";

      /// Switch between loads of impedance 4/s and 0.25 s, which resonate at 4 rad/s
      static constexpr const char* LOADS_CASE = R"({
        "params": {"freq_base": 60.0, "va_base": 1.0e6},
        "buses": [{"number": 1, "class": "Bus", "params": {"N": 1, "kv": 1.0}},
                  {"number": 2, "class": "Bus", "params": {"N": 1, "kv": 1.0}}],
        "devices": [{"class": "LoadZ", "id": "C1", "ports": {"bus": 1},
                     "params": {"N": 1, "Z": {"poles": [[0.0, 0.0]], "residues": [[[[4.0, 0.0]]]]}}},
                    {"class": "Switch", "id": "S1", "ports": {"bus1": 1, "bus2": 2}, "params": {"N": 1}},
                    {"class": "LoadZ", "id": "LD1", "ports": {"bus": 2}, "params": {"N": 1, "Z": {"E": [[0.25]]}}}]
      })";
    };
  } // namespace Testing
} // namespace GridKit
