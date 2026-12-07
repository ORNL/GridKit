/**
 * @file EMTIntegrationTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Integration of EMT cases from a state.
 */

#pragma once

#include <cmath>
#include <cstddef>
#include <numbers>
#include <sstream>

#include <nlohmann/json.hpp>

#include <GridKit/Model/EMT/ComponentImpl.hpp>
#include <GridKit/Model/EMT/StateJSONParser.hpp>
#include <GridKit/Model/EMT/SystemModel.hpp>
#include <GridKit/Model/EMT/SystemModelData.hpp>
#include <GridKit/Solver/Dynamic/Ida.hpp>
#include <GridKit/Testing/Testing.hpp>

namespace GridKit
{
  namespace Testing
  {
    class EMTIntegrationTests
    {
      using RealT   = double;
      using IdxT    = size_t;
      using SystemT = EMT::SystemModel<RealT, IdxT>;
      using SwitchT = EMT::Switch<RealT, IdxT>;
      using LoadZT  = EMT::LoadZ<RealT, IdxT>;

    public:
      /**
       * A source of peak voltage sqrt(2) at 4 rad/s behind conductance 1 and
       * a load of impedance 4/s are at bus 1, and loads of impedance 1 and
       * 0.25 s at bus 2. Told to open, the switch between the buses opens at
       * the first zero of its current. Nothing jumps there: the voltage of
       * bus 1 goes on to that of the source and its load alone, and the
       * current that the loads at bus 2 exchange decays.
       */
      TestOutcome switchOpensAtCurrentZero()
      {
        TestStatus success = true;

        constexpr const char* CASE = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 1, "kv": 1.0e-3}},
                    {"number": 2, "class": "Bus", "params": {"N": 1, "kv": 1.0e-3}}],
          "devices": [{"class": "VoltageSource", "id": "VS1", "buses": {"bus": 1},
                       "params": {"N": 1, "E": [1.0], "phi": [0.0], "omega": 4.0, "Y": {"D": [[1.0]]}}},
                      {"class": "LoadZ", "id": "C1", "buses": {"bus": 1},
                       "params": {"N": 1, "Z": {"poles": [[0.0, 0.0]], "residues": [[[[4.0, 0.0]]]]}}},
                      {"class": "Switch", "id": "S1", "buses": {"bus1": 1, "bus2": 2}, "params": {"N": 1}},
                      {"class": "LoadZ", "id": "R2", "buses": {"bus": 2}, "params": {"N": 1, "Z": {"D": [[1.0]]}}},
                      {"class": "LoadZ", "id": "L2", "buses": {"bus": 2}, "params": {"N": 1, "Z": {"E": [[0.25]]}}}]
        })";

        constexpr RealT OMEGA = 4.0;
        constexpr RealT PI    = std::numbers::pi_v<RealT>;

        // The buses take half of the peak source voltage
        constexpr RealT HALF_PEAK = HALF<RealT> * std::numbers::sqrt2_v<RealT>;

        // The current of the switch, HALF_PEAK (cos(4 t) + sin(4 t)), is zero at this time
        constexpr RealT T_OPEN  = 3.0 * PI / 16.0;
        constexpr RealT T_FINAL = 5.0 * PI / 16.0;

        nlohmann::json state;
        state["frequency"]                  = OMEGA / (TWO<RealT> * PI);
        state["buses"]["1"]["v"][0]         = {HALF_PEAK, 0.0};
        state["buses"]["2"]["v"][0]         = {HALF_PEAK, 0.0};
        state["devices"]["VS1"]["u"][0]     = {HALF_PEAK, 0.0};
        state["devices"]["VS1"]["i"][0]     = {HALF_PEAK, 0.0};
        state["devices"]["C1"]["i"][0]      = {0.0, -HALF_PEAK};
        state["devices"]["C1"]["z"]["w"][0] = {-0.25 * HALF_PEAK, 0.0};
        state["devices"]["S1"]["i12"][0]    = {HALF_PEAK, -HALF_PEAK};
        state["devices"]["S1"]["open"]      = {1.0};
        state["devices"]["R2"]["i"][0]      = {-HALF_PEAK, 0.0};
        state["devices"]["L2"]["i"][0]      = {0.0, HALF_PEAK};

        std::istringstream input(CASE);
        SystemT            system(EMT::parseSystemModelData(input));

        success *= system.allocate() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        EMT::applyState(state, system);
        success *= system.initialize() == 0;

        auto&      contact  = system.device<SwitchT>("S1");
        const auto open     = system.input(contact, EMT::SwitchInputs::open);
        success            *= isEqual(open[0], 0.0);
        success            *= system.sizeRoots() == 1;

        // The state is consistent, so the integration starts from it as given
        AnalysisManager::Sundials::Ida<RealT, IdxT> ida(&system);
        success *= ida.configureSimulation() == 0;
        success *= ida.initializeSimulation(ZERO<RealT>, false) == 0;
        success *= ida.runSimulation(T_FINAL) == 0;

        // The integrator tolerance. The errors, over one plus the closed form, rest at 4.2e-6 or less
        constexpr RealT TOL = 1.0e-5;

        const RealT v1    = system.bus("1").y(EMT::BusInternalVariables::v)[0];
        const RealT v2    = system.bus("2").y(EMT::BusInternalVariables::v)[0];
        const RealT i     = system.device<LoadZT>("L2").y(EMT::LoadZInternalVariables::i)[0];
        const RealT decay = HALF<RealT> * std::exp(-OMEGA * (T_FINAL - T_OPEN));

        success *= isEqual(open[0], 1.0);
        success *= system.sizeRoots() == 0;
        success *= isEqual(contact.y(EMT::SwitchInternalVariables::i12)[0], 0.0);
        success *= isEqual(v1, std::cos(OMEGA * T_FINAL - 0.25 * PI) - decay, TOL);
        success *= isEqual(v2, -decay, TOL);
        success *= isEqual(i, -decay, TOL);

        // An open contact carries no current, so it closes at once
        EMT::applyState(nlohmann::json::parse(R"({"devices": {"S1": {"open": [0.0]}}})"), system);
        success *= isEqual(open[0], 0.0);
        success *= system.sizeRoots() == 0;

        return success.report(__func__);
      }
    };
  } // namespace Testing
} // namespace GridKit
