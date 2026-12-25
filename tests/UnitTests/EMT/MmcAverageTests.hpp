/**
 * @file MmcAverageTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Residuals and steady state of the average EMT modular multilevel converter.
 */

#pragma once

#include <array>

#include <nlohmann/json.hpp>

#include "SystemCases.hpp"

namespace GridKit
{
  namespace Testing
  {
    class MmcAverageTests : private SystemCases
    {
      using ConverterT = EMT::MmcAverage<RealT, IdxT>;
      using Variables  = EMT::MmcAverageInternalVariables;
      using Inputs     = EMT::MmcAverageSignalInputs;

      static constexpr const char* CASE = R"({
        "params": {"freq_base": 60.0, "va_base": 2.0},
        "buses": [{"number": 1, "class": "Bus", "params": {"N": 3, "kv": 0.001}},
                  {"number": 2, "class": "Bus", "params": {"N": 1, "kv": 0.001}},
                  {"number": 3, "class": "Bus", "params": {"N": 1, "kv": 0.001}}],
        "devices": [{"class": "MmcAverage", "id": "C1", "ports": {"bus": 1, "vpos": 2, "vneg": 3},
                     "params": {"Varm": 4.0, "Ls": 0.25, "Rs": 0.25, "Lo": 0.5, "Ro": 0.5}}]
      })";

    public:
      /// Rails that are not symmetric about ground, with power into the cells
      TestOutcome residual()
      {
        TestStatus success = true;

        constexpr RealT REL_TOL = 1.0e-3;

        const auto system = makeSystem(CASE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        auto& converter = system->device<ConverterT>("C1");
        std::ranges::copy(std::array{1.0, -0.5, -0.5}, system->bus("1").y(EMT::BusInternalVariables::v).begin());
        system->bus("2").y(EMT::BusInternalVariables::v)[0] = 3.0;
        system->bus("3").y(EMT::BusInternalVariables::v)[0] = -1.0;
        std::ranges::copy(std::array{1.0, -0.5, -0.5}, converter.y(Variables::i).begin());
        converter.y(Variables::idc)[0]            = 0.5;
        system->input(converter, Inputs::mdq)[0]  = 0.5;
        system->input(converter, Inputs::ppv)[0]  = 0.5;
        system->input(converter, Inputs::pess)[0] = -0.25;

        // The rails are 1 above ground on average, and the legs draw 1.5 less the 0.5 of the cells
        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(converter.getResidual(Variables::i), {0.5, 1.25, 1.25});
        success *= rowsEqual(converter.getResidual(Variables::idc), {-0.25});
        success *= rowsEqual(converter.getResidual(Variables::idq), {1.0, 0.0});
        success *= rowsEqual(converter.getResidual(Variables::vdq), {1.0, 0.0});
        success *= rowsEqual(system->bus("1").getResidual(EMT::BusInternalVariables::v), {1.0, -0.5, -0.5});
        success *= rowsEqual(system->bus("2").getResidual(EMT::BusInternalVariables::v), {-0.5});
        success *= rowsEqual(system->bus("3").getResidual(EMT::BusInternalVariables::v), {0.5});
        success *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, kTol);

        success *= system->setAbsoluteTolerance(REL_TOL) == 0;
        success *= rowsEqual(converter.absoluteTolerance(Variables::i), {2.0 * REL_TOL, 2.0 * REL_TOL, 2.0 * REL_TOL});
        success *= rowsEqual(converter.absoluteTolerance(Variables::idc), {0.5 * REL_TOL});
        success *= rowsEqual(converter.absoluteTolerance(Variables::idq), {2.0 * REL_TOL, 2.0 * REL_TOL});
        success *= rowsEqual(converter.absoluteTolerance(Variables::vdq), {REL_TOL, REL_TOL});

        auto invalid                             = nlohmann::json::parse(CASE);
        invalid["devices"][0]["params"]["Varm"]  = 0.0;
        success                                 *= makeSystem(invalid.dump().c_str()) == nullptr;

        return success.report(__func__);
      }

      /// The converter feeds a resistor from the DC link
      TestOutcome sinusoidalState()
      {
        TestStatus success = true;

        auto data                    = nlohmann::json::parse(CASE);
        data["devices"][0]["params"] = {{"Varm", 4.0}, {"Ls", 0.0}, {"Rs", 0.25}, {"Lo", 0.25}, {"Ro", 0.5}};
        data["devices"].push_back(nlohmann::json::parse(
            R"({"class": "LoadZ", "id": "R1", "ports": {"bus": 1}, "params": {"N": 3, "Z": {"D": [[0.5, 0.0, 0.0], [0.0, 0.5, 0.0], [0.0, 0.0, 0.5]]}}})"));
        data["devices"].push_back(nlohmann::json::parse(
            R"({"class": "Battery", "id": "DC", "ports": {"vpos": 2, "vneg": 3}, "params": {"E": 4.375, "R": 1.0}})"));

        // An inductance of 0.125 at 4 rad/s drops 0.5 in quadrature, and a resistance of 0.5 drops 0.5
        auto state                  = nlohmann::json::parse(R"({
          "buses": {"2": {"v": [2.0]}, "3": {"v": [-2.0]}},
          "devices": {"C1": {"theta": [0.0], "mdq": [0.5, 0.25], "ppv": [0.0], "pess": [0.0], "idq": [1.0, 0.0], "vdq": [0.5, 0.0]},
                      "DC": {"i": [0.375]}}
        })");
        state["frequency"]          = FREQUENCY;
        state["buses"]["1"]["v"]    = balanced(0.5, 0.0);
        state["devices"]["C1"]["i"] = balanced(1.0, 0.0);
        state["devices"]["R1"]["i"] = balanced(-1.0, 0.0);
        const auto system           = makeSystem(data.dump().c_str(), state);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        success *= system->evaluateResidual() == 0;
        success *= atRest<Variables>(system->device<ConverterT>("C1"), SINUSOID_TOL);

        state["devices"]["C1"]["mdq"]  = {0.5, 0.0};
        success                       *= failsInitialization(data.dump().c_str(), state);

        return success.report(__func__);
      }
    };
  } // namespace Testing
} // namespace GridKit
