/**
 * @file DcDcTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Residuals and initial state of the EMT DC-DC converter.
 */

#pragma once

#include <nlohmann/json.hpp>

#include "SystemCases.hpp"

namespace GridKit
{
  namespace Testing
  {
    class DcDcTests : private SystemCases
    {
      using DcDcT     = EMT::DcDc<RealT, IdxT>;
      using Variables = EMT::DcDcInternalVariables;

      static constexpr const char* CASE = R"({
        "params": {"freq_base": 60.0, "va_base": 2.0},
        "buses": [{"number": 1, "class": "Bus", "params": {"N": 1, "kv": 0.001}},
                  {"number": 2, "class": "Bus", "params": {"N": 1, "kv": 0.001}},
                  {"number": 3, "class": "Bus", "params": {"N": 1, "kv": 0.001}}],
        "devices": [{"class": "DcDc", "id": "C1", "ports": {"vpos": 1, "vneg": 2, "vlow": 3},
                     "params": {"R": 0.5, "L": 0.25, "pwm": {"fc": 1000.0, "injection": false}}},
                    {"class": "LoadRLC", "id": "POS", "ports": {"bus": 1}, "params": {"N": 1, "R": [4.0], "C": [1.0]}},
                    {"class": "LoadRLC", "id": "NEG", "ports": {"bus": 2}, "params": {"N": 1, "R": [4.0], "C": [1.0]}},
                    {"class": "LoadRLC", "id": "LOW", "ports": {"bus": 3}, "params": {"N": 1, "R": [4.0], "C": [1.0]}}]
      })";

    public:
      /// A duty ratio of a half with the switching function at three quarters, for each series of the modulation
      TestOutcome residual()
      {
        TestStatus success = true;

        constexpr RealT REL_TOL = 1.0e-3;

        for (const RealT fc : {1000.0, 100.0, 16.0})
        {
          auto data                                  = nlohmann::json::parse(CASE);
          data["devices"][0]["params"]["pwm"]["fc"]  = fc;
          const auto system                          = makeSystem(data.dump().c_str());
          success                                   *= system != nullptr;
          if (!success)
          {
            return success.report(__func__);
          }
          setVariables(*system);
          success *= jacobianMatchesResidual(*system, 0.0078125, ALPHA, kTol);
        }

        const auto system = makeSystem(CASE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        setVariables(*system);
        auto& converter = system->device<DcDcT>("C1");

        // The pole is at 2, and each load draws a quarter of its voltage
        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(converter.getResidual(Variables::i), {-0.5});
        success *= rowsEqual(converter.getResidual(Variables::s), {-0.25});
        success *= rowsEqual(system->bus("1").getResidual(EMT::BusInternalVariables::v), {0.75});
        success *= rowsEqual(system->bus("2").getResidual(EMT::BusInternalVariables::v), {0.75});
        success *= rowsEqual(system->bus("3").getResidual(EMT::BusInternalVariables::v), {-2.625});

        success *= system->setAbsoluteTolerance(REL_TOL) == 0;
        success *= rowsEqual(converter.absoluteTolerance(Variables::i), {2.0 * REL_TOL});
        success *= rowsEqual(converter.absoluteTolerance(Variables::s), {REL_TOL});

        auto invalid                          = nlohmann::json::parse(CASE);
        invalid["devices"][0]["params"]["L"]  = 0.0;
        success                              *= makeSystem(invalid.dump().c_str()) == nullptr;

        return success.report(__func__);
      }

      /// The switched pole moves the current from its given value
      TestOutcome initialState()
      {
        TestStatus success = true;

        auto       state  = nlohmann::json::parse(R"({
          "buses": {"1": {"v": [3.0]}, "2": {"v": [1.0]}, "3": {"v": [-4.0]}},
          "devices": {"C1": {"duty": [0.75], "i": [1.0]}, "POS": {"i": [-0.75]}, "NEG": {"i": [-0.25]}, "LOW": {"i": [1.0]}}
        })");
        const auto system = makeSystem(CASE, state);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        success *= system->evaluateResidual() == 0;
        success *= atRest<Variables>(system->device<DcDcT>("C1"), kTol);
        success *= rowsEqual(system->device("C1").y(Variables::s), {0.75}, kTol);
        success *= rowsEqual(system->device("C1").yp(Variables::i), {-28.0}, kTol);

        // The loads take the current of the converter
        state["devices"]["C1"]["i"]  = {2.0};
        success                     *= failsInitialization(CASE, state);

        return success.report(__func__);
      }

    private:
      static void setVariables(SystemT& system)
      {
        auto& converter                                         = system.device<DcDcT>("C1");
        system.bus("1").y(EMT::BusInternalVariables::v)[0]      = 3.0;
        system.bus("2").y(EMT::BusInternalVariables::v)[0]      = -1.0;
        system.bus("3").y(EMT::BusInternalVariables::v)[0]      = 2.5;
        converter.y(Variables::i)[0]                            = 2.0;
        converter.y(Variables::s)[0]                            = 0.75;
        system.input(converter, EMT::DcDcSignalInputs::duty)[0] = 0.5;
      }
    };
  } // namespace Testing
} // namespace GridKit
