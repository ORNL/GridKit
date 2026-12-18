/**
 * @file PmuTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Residuals, outputs and steady state of the EMT phasor measurement unit.
 */

#pragma once

#include <array>
#include <cmath>
#include <format>
#include <limits>
#include <numbers>
#include <span>
#include <vector>

#include <nlohmann/json.hpp>

#include "SystemCases.hpp"

namespace GridKit
{
  namespace Testing
  {
    class PmuTests : private SystemCases
    {
      using LoadZT         = EMT::LoadZ<RealT, IdxT>;
      using PmuT           = EMT::Pmu<RealT, IdxT>;
      using VoltageSourceT = EMT::VoltageSource<RealT, IdxT>;

    public:
      /// Pmu on a three-phase bus at (0, 1, -1) with currents (3, 0, -3): squared voltages 2, active power 3 and
      /// reactive power 3 sqrt(3)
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
        constexpr RealT REL_TOL    = 1.0e-3;
        constexpr RealT VQ         = TWO<RealT> / std::numbers::sqrt3_v<RealT>;
        constexpr RealT OMEGA_BASE = TWO<RealT> * std::numbers::pi_v<RealT> * 60.0;

        // The frequency base raises the round-off of the difference, which passes at 1e-8 and not at 1e-9
        constexpr RealT PMU_TOL = 1.0e-8;

        auto& pmu = system->device<PmuT>("PMU1");

        // Three bus voltages, three Pmu and two Pll variables, and the three constant currents: the Pmu connects its own
        // input, and nothing here reads its outputs
        constexpr IdxT VMS  = 3;
        success            *= system->size() == 11;
        success            *= system->tagDifferentiable() == 0;
        success            *= system->tag() == std::vector<bool>{false, false, false, true, true, true, true, true, true, true, true};

        // Each mean moves toward its instantaneous value over half a cycle of the frequency base
        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(pmu.getResidual(EMT::PmuInternalVariables::vms), {-240.0});
        success *= rowsEqual(pmu.getResidual(EMT::PmuInternalVariables::p), {360.0});
        success *= rowsEqual(pmu.getResidual(EMT::PmuInternalVariables::q), {360.0 * std::numbers::sqrt3_v<RealT>});
        success *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, PMU_TOL);

        success *= pmu.evaluateOutputs() == 0;
        success *= rowsEqual(pmu.getOutput(EMT::PmuOutputs::vrms), {2.0});
        success *= rowsEqual(pmu.getOutput(EMT::PmuOutputs::theta), {0.25});
        success *= rowsEqual(pmu.getOutput(EMT::PmuOutputs::omega), {OMEGA_BASE + 0.5 * VQ * std::cos(0.25) + 0.5});

        // The tolerances follow the base voltage of the bus, 2 kV, and the system power base, 1 MVA
        success *= system->setAbsoluteTolerance(REL_TOL) == 0;
        success *= rowsEqual(std::span<const RealT>{system->absoluteTolerance().getData() + VMS, 3}, {4.0, 1000.0, 1000.0});

        return success.report(__func__);
      }

      /// Operators read the outputs of a Pmu, which read its Pll, through the signals that follow them
      TestOutcome outputReference()
      {
        TestStatus success = true;

        auto read = nlohmann::json::parse(CASE);
        read["buses"].push_back(nlohmann::json::parse(R"({"number": 2, "class": "Bus", "params": {"N": 1, "kv": 1.0}})"));
        for (const char* output : {"omega", "theta", "vrms"})
        {
          read["devices"].push_back(nlohmann::json::parse(std::format(
              R"({{"class": "VectorFit", "id": "{0}", "inputs": {{"u": "PMU1.{0}"}}, "outputs": {{"y": 2}}, "params": {{"D": [[0.5]]}}}})",
              output)));
        }
        const auto system = makeSystem(read.dump().c_str());

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        setVariables(*system);
        constexpr RealT REL_TOL    = 1.0e-3;
        constexpr RealT VQ         = TWO<RealT> / std::numbers::sqrt3_v<RealT>;
        constexpr RealT OMEGA_BASE = TWO<RealT> * std::numbers::pi_v<RealT> * 60.0;

        // The frequency base raises the round-off of the difference, which passes at 1e-8 and not at 1e-9
        constexpr RealT PMU_TOL = 1.0e-8;

        // Four bus voltages, three Pmu and two Pll variables, the three constant currents, and the signals of `omega`, `theta`
        // and `vrms`
        constexpr IdxT OMEGA  = 12;
        constexpr IdxT THETA  = 13;
        constexpr IdxT VRMS   = 14;
        success              *= system->size() == 15;

        // The signals start at zero, so their residuals are the outputs
        success *= system->evaluateResidual() == 0;
        success *= isEqual(system->getResidual().getData()[OMEGA], OMEGA_BASE + 0.5 * VQ * std::cos(0.25) + 0.5);
        success *= isEqual(system->getResidual().getData()[THETA], 0.25);
        success *= isEqual(system->getResidual().getData()[VRMS], 2.0);
        success *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, PMU_TOL);

        // The signals take the tolerances of the outputs
        success *= system->setAbsoluteTolerance(REL_TOL) == 0;
        success *= isEqual(system->absoluteTolerance().getData()[OMEGA], REL_TOL * OMEGA_BASE);
        success *= isEqual(system->absoluteTolerance().getData()[THETA], REL_TOL);
        success *= isEqual(system->absoluteTolerance().getData()[VRMS], 2.0);

        // The memory driven by vrms takes the signal tolerance divided by the pole magnitude.
        auto filter                         = read;
        filter["devices"].back()["params"]  = nlohmann::json::parse(R"({"poles": [[-4.0, 0.0]], "residues": [[[[1.0, 0.0]]]]})");
        const auto filtered                 = makeSystem(filter.dump().c_str());
        success                            *= filtered && filtered->setAbsoluteTolerance(REL_TOL) == 0
                   && rowsEqual(filtered->device<EMT::VectorFit<RealT, IdxT>>("vrms").absoluteTolerance(EMT::VectorFitInternalVariables::w), {0.5});

        // A dead bus has no RMS voltage
        const auto dead  = makeSystem(read.dump().c_str());
        success         *= dead != nullptr && dead->evaluateResidual() == 0 && isEqual(dead->getResidual().getData()[VRMS], 0.0);

        return success.report(__func__);
      }

      /// Pmu on a three-phase bus between a source of 1 V RMS behind a unit conductance and a unit resistance, at the frequency base
      TestOutcome sinusoidalState()
      {
        TestStatus success = true;

        constexpr RealT OMEGA_BASE = TWO<RealT> * std::numbers::pi_v<RealT> * 60.0;
        constexpr RealT SHIFT      = TWO<RealT> * std::numbers::pi_v<RealT> / THREE<RealT>;
        constexpr RealT HALF_PEAK  = HALF<RealT> * std::numbers::sqrt2_v<RealT>;

        const std::array<RealT, 3> phi{ZERO<RealT>, -SHIFT, SHIFT};

        auto balanced                             = nlohmann::json::parse(R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 3, "kv": 2.0}}],
          "devices": [{"class": "VoltageSource", "id": "VS1", "buses": {"bus": 1},
                       "params": {"N": 3, "E": [1.0, 1.0, 1.0], "Y": {"D": [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]}}},
                      {"class": "LoadZ", "id": "LD1", "buses": {"bus": 1},
                       "params": {"N": 3, "Z": {"D": [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]}}},
                      {"class": "Pmu", "id": "PMU1", "inputs": {"v": 1, "i": "VS1.i"}, "params": {"pll": {"Kp": 0.5, "Ki": 0.25}}}]
        })");
        balanced["devices"][0]["params"]["phi"]   = phi;
        balanced["devices"][0]["params"]["omega"] = OMEGA_BASE;

        // The conductance and the load each take half of the peak source voltage, and the angle advances at the frequency
        auto state = nlohmann::json::parse(R"({
          "frequency": 60.0,
          "devices": {"PMU1": {"p": [0.75], "q":[0.0], "theta": [0.0]}}
        })");
        for (IdxT phase = 0; phase < phi.size(); ++phase)
        {
          const RealT real                     = HALF_PEAK * std::cos(phi[phase]);
          const RealT imaginary                = HALF_PEAK * std::sin(phi[phase]);
          state["buses"]["1"]["v"][phase]      = {real, imaginary};
          state["devices"]["PMU1"]["v"][phase] = {real, imaginary};
          state["devices"]["VS1"]["i"][phase]  = {real, imaginary};
          state["devices"]["LD1"]["i"][phase]  = {-real, -imaginary};
        }

        state["devices"]["PMU1"]["i"]     = state["devices"]["VS1"]["i"];
        state["devices"]["PMU1"]["omega"] = {OMEGA_BASE};
        state["devices"]["PMU1"]["vrms"]  = {std::sqrt(0.75)};
        const auto system                 = makeSystem(balanced.dump().c_str(), state);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        auto& source = system->device<VoltageSourceT>("VS1");
        auto& load   = system->device<LoadZT>("LD1");
        auto& pmu    = system->device<PmuT>("PMU1");
        auto& pll    = pmu.submodel(EMT::PmuSubmodels::pll);

        // The state is the steady state of the case at time zero
        success *= rowsEqual(pll.yp(EMT::PllInternalVariables::theta), {OMEGA_BASE});
        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(system->bus("1").getResidual(EMT::BusInternalVariables::v), {0.0, 0.0, 0.0});
        success *= rowsEqual(source.getResidual(EMT::VoltageSourceInternalVariables::u), {0.0, 0.0, 0.0});
        success *= rowsEqual(source.getResidual(EMT::VoltageSourceInternalVariables::i), {0.0, 0.0, 0.0});
        success *= rowsEqual(load.getResidual(EMT::LoadZInternalVariables::i), {0.0, 0.0, 0.0});
        success *= isEqual(pll.getResidual(EMT::PllInternalVariables::theta)[0], 0.0, std::numeric_limits<RealT>::epsilon() * OMEGA_BASE);
        success *= rowsEqual(pll.getResidual(EMT::PllInternalVariables::x), {0.0});

        // The means rest at 2.7e-14 from the rounding of the sums over the phases
        constexpr RealT MEAN_TOL = 3.0e-14;

        success *= isEqual(pmu.getResidual(EMT::PmuInternalVariables::vms)[0], 0.0, MEAN_TOL);
        success *= isEqual(pmu.getResidual(EMT::PmuInternalVariables::p)[0], 0.0, MEAN_TOL);
        success *= isEqual(pmu.getResidual(EMT::PmuInternalVariables::q)[0], 0.0, MEAN_TOL);

        return success.report(__func__);
      }

    private:
      /// Pmu on a three-phase bus of base voltage 2 kV
      static constexpr const char* CASE = R"({
        "params": {"freq_base": 60.0, "va_base": 1.0e6},
        "buses": [{"number": 1, "class": "Bus", "params": {"N": 3, "kv": 2.0}}],
        "devices": [{"class": "Pmu", "id": "PMU1", "inputs": {"v": 1}, "params": {"pll": {"Kp": 0.5, "Ki": 0.25}}}]
      })";

      static void setVariables(SystemT& system)
      {
        auto v                                     = system.bus("1").y(EMT::BusInternalVariables::v);
        v[1]                                       = 1.0;
        v[2]                                       = -1.0;
        auto& pmu                                  = system.device<PmuT>("PMU1");
        pmu.y(EMT::PmuInternalVariables::vms)[0]   = 4.0;
        auto i                                     = system.input(pmu, EMT::PmuInputs::i);
        i[0]                                       = 3.0;
        i[2]                                       = -3.0;
        auto& pll                                  = pmu.submodel(EMT::PmuSubmodels::pll);
        pll.y(EMT::PllInternalVariables::theta)[0] = 0.25;
        pll.y(EMT::PllInternalVariables::x)[0]     = 0.5;
      }
    };
  } // namespace Testing
} // namespace GridKit
