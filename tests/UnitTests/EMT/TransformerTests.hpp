/**
 * @file TransformerTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Residuals, monitors and steady state of the EMT transformer.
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
    class TransformerTests : private SystemCases
    {
      using LoadRLCT     = EMT::LoadRLC<RealT, IdxT>;
      using TransformerT = EMT::Transformer<RealT, IdxT>;

    public:
      /// Wye to delta transformer of unit ratings with winding 1 saturated on phase a
      TestOutcome residual()
      {
        TestStatus success = true;

        constexpr const char* CASE = R"({
          "params": {"freq_base": 60.0, "va_base": 2.0},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 3, "kv": 0.001}},
                    {"number": 2, "class": "Bus", "params": {"N": 3, "kv": 0.001}}],
          "devices": [{"class": "Transformer", "id": "T1", "ports": {"bus1": 1, "bus2": 2},
                       "params": {"S": 1.0, "V1": 1.0, "V2": 1.0, "f": 60.0, "R": 0.5, "X": 0.5, "I0": 0.5, "P0": 0.1, "tap": 1.1, "split": 0.35,
                                  "P2": [[1.0, 0.0, -1.0], [-1.0, 1.0, 0.0], [0.0, -1.0, 1.0]]}}]
        })";

        const auto system = makeSystem(CASE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        using Variables = EMT::TransformerInternalVariables;
        using Monitors  = EMT::TransformerMonitorableVariables;

        auto& transformer                                   = system->device<TransformerT>("T1");
        system->bus("1").y(EMT::BusInternalVariables::v)[0] = 1.0;
        transformer.y(Variables::i12)[0]                    = 0.5;
        transformer.y(Variables::psi1)[0]                   = 2.0;

        success *= system->tagDifferentiable() == 0;
        success *= transformer.tag() == std::vector<bool>(9, true);

        // The curvature of the saturation ramp raises the error of the difference, which passes at 1e-10 and not at 1e-11
        constexpr RealT TRANSFORMER_TOL = 1.0e-10;

        const RealT PEAK  = std::sqrt(TWO<RealT> / THREE<RealT>);
        const RealT DELTA = std::numbers::sqrt2_v<RealT> / THREE<RealT>;
        const RealT e1    = transformer.monitored(Monitors::e1).value(0);
        const RealT e2    = transformer.monitored(Monitors::e2).value(0);
        // Convert the monitored currents from the system base to the transformer rating for the winding equations.
        const RealT im1   = TWO<RealT> * transformer.monitored(Monitors::im1).value(0);
        const RealT im2   = TWO<RealT> * transformer.monitored(Monitors::im2).value(0);
        const RealT iw1   = TWO<RealT> * transformer.monitored(Monitors::iw1).value(0);
        const RealT iw2   = TWO<RealT> * transformer.monitored(Monitors::iw2).value(0);

        // Winding equations of phase a, with half of R in each winding and the core split 0.35 to 0.65.
        // Winding 1 is past its knee at 1.2, where the slope changes from 1/Lm to 1/Lsat = 1.
        const RealT INV_LM  = std::sqrt(0.5 * 0.5 - 0.1 * 0.1);
        const RealT g1      = 2.0 * INV_LM + (ONE<RealT> - INV_LM) * 0.8;
        success            *= system->size() == 15;
        success            *= transformer.monitored(Monitors::iw2).size == 3;
        success            *= isEqual(transformer.monitored(Monitors::i12).value(0), 0.5);
        success            *= isEqual(transformer.monitored(Monitors::psi1).value(0), 2.0);
        success            *= isEqual(transformer.monitored(Monitors::psi2).value(0), 0.0);
        success            *= isEqual(e1, ONE<RealT> / PEAK - 0.25 * iw1);
        success            *= isEqual(e2, -1.1 * 0.25 * iw2);
        success            *= isEqual(im2, 0.65 * 0.1 * e2);
        success            *= isEqual(iw1, im1 + 0.5);
        success            *= isEqual(iw2, 1.1 * (im2 - 0.5));
        success            *= isEqual(im1, 0.35 * (g1 + 0.1 * e1));

        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(system->bus("1").getResidual(EMT::BusInternalVariables::v), {-PEAK * iw1, 0.0, 0.0});
        success *= rowsEqual(system->bus("2").getResidual(EMT::BusInternalVariables::v), {-DELTA * iw2, DELTA * iw2, 0.0});
        success *= rowsEqual(transformer.getResidual(Variables::i12), {e2 - e1, 0.0, 0.0});
        success *= rowsEqual(transformer.getResidual(Variables::psi1), {-e1, 0.0, 0.0});
        success *= rowsEqual(transformer.getResidual(Variables::psi2), {-e2, 0.0, 0.0});
        success *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, TRANSFORMER_TOL);

        return success.report(__func__);
      }

      /// Transformer of unit bases between an inductor at bus 1 and a capacitor at bus 2, at half and full voltage
      TestOutcome sinusoidalState()
      {
        TestStatus success = true;

        constexpr RealT SQRT3 = std::numbers::sqrt3_v<RealT>;

        // Line-to-line voltage sqrt(1.5) and power 1.5 give peak bases of one
        auto  data   = nlohmann::json::parse(R"({
          "params": {"freq_base": 60.0, "va_base": 1.0},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 3, "kv": 0.001}},
                    {"number": 2, "class": "Bus", "params": {"N": 3, "kv": 0.001}}],
          "devices": [{"class": "Transformer", "id": "T1", "ports": {"bus1": 1, "bus2": 2},
                       "params": {"S": 1.5, "X": 1.0, "I0": 1.0, "Lsat": 0.5}},
                      {"class": "LoadRLC", "id": "LD1", "ports": {"bus": 1}, "params": {"N": 3, "L": [0.5, 0.5, 0.5]}},
                      {"class": "LoadRLC", "id": "LD2", "ports": {"bus": 2}, "params": {"N": 3, "C": [0.25, 0.25, 0.25]}}]
        })");
        auto& params = data["devices"][0]["params"];
        params["V1"] = std::sqrt(1.5);
        params["V2"] = std::sqrt(1.5);
        params["f"]  = FREQUENCY;

        // Series current j/2 from bus 1 to bus 2, which leads the voltage across the reactance of 1.
        // Each node takes half of the magnetizing current, -j/4 at bus 1 and -j/2 at bus 2.
        nlohmann::json state;
        state["frequency"]           = FREQUENCY;
        state["buses"]["1"]["v"]     = balanced(0.5, 0.0);
        state["buses"]["2"]["v"]     = balanced(1.0, 0.0);
        auto& i12                    = state["devices"]["T1"]["i12"];
        i12                          = balanced(0.0, 0.5);
        state["devices"]["LD1"]["i"] = balanced(0.0, 0.25);
        state["devices"]["LD2"]["i"] = balanced(0.0, -1.0);

        const auto system                          = makeSystem(data.dump().c_str(), state);
        auto       saturated                       = data;
        saturated["devices"][0]["params"]["knee"]  = 0.95;
        success                                   *= failsInitialization(saturated.dump().c_str(), state);
        i12                                        = balanced(0.0, 0.25);
        success                                   *= failsInitialization(data.dump().c_str(), state);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        using Variables = EMT::TransformerInternalVariables;

        auto& transformer = system->device<TransformerT>("T1");
        auto& inductor    = system->device<LoadRLCT>("LD1");

        // The flux linkage lags the node voltage by a quarter period
        success *= rowsEqual(transformer.y(Variables::psi1), {0.0, -0.25 * SQRT3, 0.25 * SQRT3}, SINUSOID_TOL);
        success *= rowsEqual(transformer.y(Variables::psi2), {0.0, -0.5 * SQRT3, 0.5 * SQRT3}, SINUSOID_TOL);
        success *= rowsEqual(transformer.yp(Variables::i12), {-2.0, 1.0, 1.0}, SINUSOID_TOL);
        success *= rowsEqual(transformer.yp(Variables::psi1), {2.0, -1.0, -1.0}, SINUSOID_TOL);
        success *= rowsEqual(transformer.yp(Variables::psi2), {4.0, -2.0, -2.0}, SINUSOID_TOL);

        // The state is the steady state of the case
        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(system->bus("1").getResidual(EMT::BusInternalVariables::v), {0.0, 0.0, 0.0}, SINUSOID_TOL);
        success *= rowsEqual(system->bus("2").getResidual(EMT::BusInternalVariables::v), {0.0, 0.0, 0.0}, SINUSOID_TOL);
        success *= rowsEqual(transformer.getResidual(Variables::i12), {0.0, 0.0, 0.0}, SINUSOID_TOL);
        success *= rowsEqual(transformer.getResidual(Variables::psi1), {0.0, 0.0, 0.0}, SINUSOID_TOL);
        success *= rowsEqual(transformer.getResidual(Variables::psi2), {0.0, 0.0, 0.0}, SINUSOID_TOL);
        success *= rowsEqual(inductor.getResidual(EMT::LoadRLCInternalVariables::i_l), {0.0, 0.0, 0.0}, SINUSOID_TOL);

        return success.report(__func__);
      }

      /// Two transformers in parallel between dead buses
      TestOutcome deadState()
      {
        TestStatus success = true;

        constexpr const char* CASE = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 3, "kv": 0.001}},
                    {"number": 2, "class": "Bus", "params": {"N": 3, "kv": 0.001}}],
          "devices": [{"class": "Transformer", "id": "T1", "ports": {"bus1": 1, "bus2": 2},
                       "params": {"S": 1.0, "V1": 1.0, "V2": 1.0, "f": 60.0, "X": 0.5, "I0": 0.5}},
                      {"class": "Transformer", "id": "T2", "ports": {"bus1": 1, "bus2": 2},
                       "params": {"S": 1.0, "V1": 1.0, "V2": 1.0, "f": 60.0, "X": 0.5, "I0": 0.5}}]
        })";

        const nlohmann::json constants = {0.0, 0.0, 0.0};

        nlohmann::json state;
        state["frequency"]            = 60.0;
        state["buses"]["1"]["v"]      = balanced(0.0, 0.0);
        state["buses"]["2"]["v"]      = balanced(0.0, 0.0);
        state["devices"]["T1"]["i12"] = constants;
        state["devices"]["T2"]["i12"] = constants;

        const auto system  = makeSystem(CASE, state);
        success           *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        auto& transformer  = system->device<TransformerT>("T1");
        success           *= rowsEqual(transformer.y(EMT::TransformerInternalVariables::psi1), {0.0, 0.0, 0.0});
        success           *= rowsEqual(transformer.yp(EMT::TransformerInternalVariables::psi1), {0.0, 0.0, 0.0});

        // The frequencies of the buses differ
        auto frequencies                = state;
        frequencies["buses"]["2"]["v"]  = constants;
        success                        *= failsInitialization(CASE, frequencies);

        // A current that circulates balances at both buses, and its voltage across the reactances is zero at the initial time
        state["devices"]["T1"]["i12"]  = {{0.5, 0.0}, {0.0, 0.0}, {0.0, 0.0}};
        state["devices"]["T2"]["i12"]  = {{-0.5, 0.0}, {0.0, 0.0}, {0.0, 0.0}};
        success                       *= failsInitialization(CASE, state);

        return success.report(__func__);
      }
    };
  } // namespace Testing
} // namespace GridKit
