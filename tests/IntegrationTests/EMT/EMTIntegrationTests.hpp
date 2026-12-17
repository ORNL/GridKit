/**
 * @file EMTIntegrationTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Integration of EMT cases from a state.
 */

#pragma once

#include <cmath>
#include <complex>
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
        state["frequency"]               = OMEGA / (TWO<RealT> * PI);
        state["buses"]["1"]["v"][0]      = {HALF_PEAK, 0.0};
        state["buses"]["2"]["v"][0]      = {HALF_PEAK, 0.0};
        state["devices"]["VS1"]["i"][0]  = {HALF_PEAK, 0.0};
        state["devices"]["C1"]["i"][0]   = {0.0, -HALF_PEAK};
        state["devices"]["S1"]["i12"][0] = {HALF_PEAK, -HALF_PEAK};
        state["devices"]["S1"]["open"]   = {0.0};
        state["devices"]["R2"]["i"][0]   = {-HALF_PEAK, 0.0};
        state["devices"]["L2"]["i"][0]   = {0.0, HALF_PEAK};

        std::istringstream input(CASE);
        auto               data = EMT::parseSystemModelData(input);
        EMT::applyState(state, data);
        SystemT system(data);

        success *= system.allocate() == 0;
        if (!success)
        {
          return success.report(__func__);
        }

        auto&      contact  = system.device<SwitchT>("S1");
        const auto open     = system.input(contact, EMT::SwitchInputs::open);
        success            *= isEqual(open[0], 0.0);

        // The state is consistent, so the integration starts from it as given
        AnalysisManager::Sundials::Ida<RealT, IdxT> ida(&system);
        success *= ida.configureSimulation() == 0;
        system.set(contact, EMT::SwitchInputs::open, {1.0});
        success *= system.sizeRoots() == 1;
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
        system.set(contact, EMT::SwitchInputs::open, {0.0});
        success *= isEqual(open[0], 0.0);
        success *= system.sizeRoots() == 0;

        return success.report(__func__);
      }

    private:
      static constexpr const char* SWITCHED_LINE = R"({
          "params": {"freq_base": 60, "va_base": 1},
          "buses": [{"class": "Bus", "number": 1, "params": {"N": 1, "kv": 0.001}},
                    {"class": "Bus", "number": 2, "params": {"N": 1, "kv": 0.001}},
                    {"class": "Bus", "number": 3, "params": {"N": 1, "kv": 0.001}}],
          "devices": [{"class": "VoltageSource", "id": "V", "buses": {"bus": 1},
                       "params": {"N": 1, "E": [1.4142135623730951], "omega": 0, "Y": {"D": [[1]]}}},
                      {"class": "Switch", "id": "S", "buses": {"bus1": 1, "bus2": 2}, "params": {"N": 1}},
                      {"class": "LineDistributed", "id": "L", "buses": {"bus1": 2, "bus2": 3},
                       "params": {"N": 1, "K": 1, "conductors": [1], "Yc": {"D": [[1]]},
                                  "H": {"K": 1, "modes": [{"tau": 0.005, "H": {"D": [[0.25]]}},
                                                          {"tau": 0.01, "H": {"D": [[0.75]]}}]}}},
                      {"class": "LoadZ", "id": "R", "buses": {"bus": 3}, "params": {"N": 1, "Z": {"D": [[3]]}}}]
        })";
      static constexpr const char* OPEN_STATE    = R"({
          "buses": {"1": {"v": [2]}, "2": {"v": [0]}, "3": {"v": [0]}},
          "devices": {"V": {"i": [0]}, "S": {"i12": [0], "open": [1]},
                      "L": {"i_ref1": [0], "i_ref2": [0]}, "R": {"i": [0]}}
        })";

    public:
      // A matched source drives the line through S. The load resistance is three times
      // the surge impedance, so half of the incident voltage returns to the source.
      TestOutcome distributedReflections()
      {
        TestStatus         success = true;
        std::istringstream input(SWITCHED_LINE);
        auto               data = EMT::parseSystemModelData(input);
        EMT::applyState(nlohmann::json::parse(OPEN_STATE), data);
        long steps = 0;
        for (RealT dt : {0.0, 0.0007, 0.0037})
        {
          SystemT system(data);
          success *= system.allocate() == 0;
          if (!success)
          {
            return success.report(__func__);
          }
          AnalysisManager::Sundials::Ida<RealT, IdxT> ida(&system);
          ida.setTolerance(1.e-7);
          success *= ida.configureSimulation() == 0;
          success *= ida.initializeSimulation(0.0, false) == 0;
          ida.setStopTime(0.1);
          success            *= ida.runSimulation(0.1, dt) == 0;
          auto&      contact  = system.device<SwitchT>("S");
          const auto jump     = system.set(contact, EMT::SwitchInputs::open, {0.0});
          success            *= jump;
          success            *= ida.restartSimulation(0.1, jump) == 0;
          success            *= isEqual(system.nextArrival(), 0.105);

          // The reflected wave traverses the same two delays a second time.
          const auto check = [&](RealT t)
          {
            const auto step = [t](RealT arrival)
            { return t > arrival ? 1.0 : 0.0; };
            const RealT receive  = 1.5 * (0.25 * step(0.105) + 0.75 * step(0.11));
            const RealT send     = 1.0 + 0.5 * (0.0625 * step(0.11) + 0.375 * step(0.115) + 0.5625 * step(0.12));
            success             *= isEqual(system.bus("2").y(EMT::BusInternalVariables::v)[0], send, 1.e-7);
            success             *= isEqual(system.bus("3").y(EMT::BusInternalVariables::v)[0], receive, 1.e-7);
          };
          success *= ida.runSimulation(0.14, dt, check) == 0;
          if (dt == 0.0)
          {
            steps = ida.getStats().num_steps_;
          }
          success *= ida.getStats().num_steps_ == steps;
        }
        return success.report(__func__);
      }

      /// A short pulse returns to zero before its first arrival. Its peak must survive a long quiet interval.
      TestOutcome distributedPulse()
      {
        TestStatus success                            = true;
        auto       circuit                            = nlohmann::json::parse(SWITCHED_LINE);
        circuit["devices"][2]["params"]["H"]["modes"] = nlohmann::json::parse(R"([
          {"tau": 0.1, "H": {"poles": [[-1000, 0], [-2000, 0]], "residues": [[[[1000, 0], [-2000, 0]]]]}}
        ])");
        circuit["devices"][3]["params"]["Z"]["D"]     = {{1.0}};
        std::istringstream input(circuit.dump());
        auto               data = EMT::parseSystemModelData(input);
        EMT::applyState(nlohmann::json::parse(OPEN_STATE), data);
        SystemT system(data);
        success *= system.allocate() == 0;
        if (!success)
        {
          return success.report(__func__);
        }

        AnalysisManager::Sundials::Ida<RealT, IdxT> ida(&system);
        ida.setMaxOrder(2);
        ida.setMaxSteps(5000);
        ida.setTolerance(1.e-7);
        success *= ida.configureSimulation() == 0;
        success *= ida.initializeSimulation(0.0, false) == 0;
        ida.setStopTime(0.1);
        success     *= ida.runSimulation(0.1) == 0;
        success     *= system.set(system.device<SwitchT>("S"), EMT::SwitchInputs::open, {0.0});
        success     *= ida.restartSimulation(0.1, true) == 0;
        RealT error  = 0.0;
        success     *= ida.runSimulation(0.5, 0.0001, [&](RealT t)
                                     {
          const RealT v=system.bus("3").y(EMT::BusInternalVariables::v)[0];
          const RealT x=std::exp(-1000.0*std::max(0.0,t-0.2));
          error=std::max(error,std::abs(v-(x*x-x))); })
                   == 0;
        success *= error < 1.e-5;
        return success.report(__func__);
      }

      /// Compare a matched line to its sinusoidal transfer function, including a fitted pole and two travel times.
      TestOutcome distributedSinusoid()
      {
        TestStatus                success = true;
        constexpr const char*     CASE    = R"({
          "params": {"freq_base": 60, "va_base": 1},
          "buses": [{"class": "Bus", "number": 1, "params": {"N": 1, "kv": 0.001}},
                    {"class": "Bus", "number": 2, "params": {"N": 1, "kv": 0.001}}],
          "devices": [{"class": "VoltageSource", "id": "V", "buses": {"bus": 1},
                       "params": {"N": 1, "E": [1.4142135623730951], "omega": 4, "Y": {"D": [[1]]}}},
                      {"class": "LineDistributed", "id": "L", "buses": {"bus1": 1, "bus2": 2},
                       "params": {"N": 1, "K": 1, "conductors": [1], "Yc": {"D": [[1]]},
                                  "H": {"K": 1, "modes": [{"tau": 0.00001, "H": {"D": [[0.5]]}},
                                                          {"tau": 0.0125, "H": {"poles": [[-2, 0]], "residues": [[[[1, 0]]]]}}]}}},
                      {"class": "LoadZ", "id": "R", "buses": {"bus": 2}, "params": {"N": 1, "Z": {"D": [[1]]}}}]
        })";
        const std::complex<RealT> s{0.0, 4.0};
        const auto                H = 0.5 * std::exp(-1.e-5 * s) + std::exp(-0.0125 * s) / (s + 2.0);
        nlohmann::json            state;
        state["frequency"]                 = 2.0 / std::numbers::pi;
        state["buses"]["1"]["v"][0]        = {1.0, 0.0};
        state["buses"]["2"]["v"][0]        = {H.real(), H.imag()};
        state["devices"]["V"]["i"][0]      = {1.0, 0.0};
        state["devices"]["L"]["i_ref1"][0] = {2.0, 0.0};
        state["devices"]["L"]["i_ref2"][0] = {0.0, 0.0};
        state["devices"]["R"]["i"][0]      = {-H.real(), -H.imag()};

        std::istringstream input(CASE);
        auto               data = EMT::parseSystemModelData(input);
        EMT::applyState(state, data);
        SystemT system(data);
        success *= system.allocate() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        AnalysisManager::Sundials::Ida<RealT, IdxT> ida(&system);
        ida.setTolerance(1.e-7);
        ida.setMaxSteps(5000);
        success     *= ida.configureSimulation() == 0;
        success     *= ida.initializeSimulation(0.0, false) == 0;
        RealT error  = 0.0;
        success     *= ida.runSimulation(2.0, 0.001, [&](RealT t)
                                     {
          const auto v=system.bus("2").y(EMT::BusInternalVariables::v)[0];
          error=std::max(error,std::abs(v-(H*std::exp(s*t)).real())); })
                   == 0;
        success *= error < 1.e-5;
        // A step limited to the shorter travel time would take at least 200,000 steps.
        success *= ida.getStats().num_steps_ < 2000;
        return success.report(__func__);
      }
    };
  } // namespace Testing
} // namespace GridKit
