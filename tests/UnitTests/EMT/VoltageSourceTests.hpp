/**
 * @file VoltageSourceTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Residuals and steady state of the EMT voltage source.
 */

#pragma once

#include <numbers>

#include <nlohmann/json.hpp>

#include "SystemCases.hpp"

namespace GridKit
{
  namespace Testing
  {
    class VoltageSourceTests : private SystemCases
    {
      using LoadZT         = EMT::LoadZ<RealT, IdxT>;
      using VoltageSourceT = EMT::VoltageSource<RealT, IdxT>;

    public:
      /// Unit source behind a unit conductance on a single-phase bus, at time zero
      TestOutcome residual()
      {
        TestStatus success = true;

        constexpr const char* CASE = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 1, "kv": 1.0}}],
          "devices": [{"class": "VoltageSource", "id": "VS1", "buses": {"bus": 1},
                       "params": {"N": 1, "E": [1.0], "omega": 1.0, "Y": {"D": [[1.0]]}}}]
        })";

        const auto system = makeSystem(CASE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        auto& source = system->device<VoltageSourceT>("VS1");

        system->bus("1").y(EMT::BusInternalVariables::v)[0]  = 1.0;
        source.y(EMT::VoltageSourceInternalVariables::u)[0]  = 0.5;
        source.y(EMT::VoltageSourceInternalVariables::i)[0]  = 0.125;
        success                                             *= system->evaluateResidual() == 0;
        success                                             *= rowsEqual(system->bus("1").getResidual(EMT::BusInternalVariables::v), {0.125});
        success                                             *= rowsEqual(source.getResidual(EMT::VoltageSourceInternalVariables::u), {std::numbers::sqrt2_v<RealT> - 1.5});
        success                                             *= rowsEqual(source.getResidual(EMT::VoltageSourceInternalVariables::i), {0.375});
        success                                             *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, kTol);

        // The admittance differentiates the branch voltage, not the current.
        auto capacitive                               = nlohmann::json::parse(CASE);
        capacitive["devices"][0]["params"]["Y"]["E"]  = {{0.125}};
        const auto shunted                            = makeSystem(capacitive.dump().c_str());
        success                                      *= shunted && shunted->tagDifferentiable() == 0
                   && shunted->tag() == std::vector<bool>{false, true, false};

        // The admittance has the dimensions of the source
        auto misshaped                               = nlohmann::json::parse(CASE);
        misshaped["devices"][0]["params"]["Y"]["D"]  = {{1.0, 0.0}, {0.0, 1.0}};
        success                                     *= makeSystem(misshaped.dump().c_str()) == nullptr;

        auto offsets                            = nlohmann::json::parse(CASE);
        offsets["devices"][0]["params"]["phi"]  = {0.0, 0.5};
        success                                *= makeSystem(offsets.dump().c_str()) == nullptr;

        return success.report(__func__);
      }

      /// Source of 1 V RMS behind a unit conductance and a load of impedance 0.25 s on a single-phase bus, at 4 rad/s
      TestOutcome sinusoidalState()
      {
        TestStatus success = true;

        constexpr const char* CASE = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 1, "kv": 1.0}}],
          "devices": [{"class": "VoltageSource", "id": "VS1", "buses": {"bus": 1},
                       "params": {"N": 1, "E": [1.0], "phi": [0.0], "omega": 4.0, "Y": {"D": [[1.0]]}}},
                      {"class": "LoadZ", "id": "LD1", "buses": {"bus": 1}, "params": {"N": 1, "Z": {"E": [[0.25]]}}}]
        })";

        // The conductance and the load each take half of the peak source voltage, a quarter period apart
        constexpr RealT HALF_PEAK = HALF<RealT> * std::numbers::sqrt2_v<RealT>;

        nlohmann::json state;
        state["frequency"]              = FREQUENCY;
        state["buses"]["1"]["v"][0]     = {HALF_PEAK, HALF_PEAK};
        state["devices"]["VS1"]["i"][0] = {HALF_PEAK, -HALF_PEAK};
        state["devices"]["LD1"]["i"][0] = {-HALF_PEAK, HALF_PEAK};

        const auto system = makeSystem(CASE, state);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        auto& source = system->device<VoltageSourceT>("VS1");
        auto& load   = system->device<LoadZT>("LD1");

        system->updateTime(0.25, ZERO<RealT>);
        success *= system->initialize() == 0;

        // The state is the steady state of the case at time zero
        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(system->bus("1").getResidual(EMT::BusInternalVariables::v), {0.0});
        success *= rowsEqual(source.getResidual(EMT::VoltageSourceInternalVariables::u), {0.0});
        success *= rowsEqual(source.getResidual(EMT::VoltageSourceInternalVariables::i), {0.0});
        success *= rowsEqual(load.getResidual(EMT::LoadZInternalVariables::i), {0.0});

        return success.report(__func__);
      }
    };
  } // namespace Testing
} // namespace GridKit
