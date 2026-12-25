/**
 * @file MmcTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Initial state, cells and Jacobian of the EMT modular multilevel converter.
 */

#pragma once

#include <nlohmann/json.hpp>

#include "SystemCases.hpp"

namespace GridKit
{
  namespace Testing
  {
    class MmcTests : private SystemCases
    {
      using ConverterT = EMT::Mmc<RealT, IdxT>;
      using Variables  = EMT::MmcInternalVariables;
      using Inputs     = EMT::MmcSignalInputs;

      /// Four cells in each arm, of which one is photovoltaic and one is storage
      static constexpr const char* CASE = R"({
        "params": {"freq_base": 60.0, "va_base": 1024.0},
        "buses": [{"number": 1, "class": "Bus", "params": {"N": 3, "kv": 0.0625}},
                  {"number": 2, "class": "Bus", "params": {"N": 1, "kv": 0.0625}},
                  {"number": 3, "class": "Bus", "params": {"N": 1, "kv": 0.0625}}],
        "devices": [{"class": "Mmc", "id": "C1", "ports": {"bus": 1, "vpos": 2, "vneg": 3},
                     "params": {"Nnormal": 2, "Npv": 1, "Ness": 1, "grouped": false, "Vsm": 32.0, "Csm": 0.0625,
                                "Ls": 0.0, "Rs": 0.25, "Lo": 0.25, "Ro": 0.5, "Kcirc": 4.0, "Ke": 0.5, "Kb": 2.0, "Kbal": 0.5,
                                "Vpv": 16.0, "Vess": 16.0, "Ress": 0.25, "Ldc": 0.0625, "Cdc": 0.0625, "Kdc": 2.0, "Kpv": 0.5,
                                "Ti": 0.25, "Tv": 0.5, "pwm": {"fc": 1000.0, "injection": false}}},
                    {"class": "LoadZ", "id": "R1", "ports": {"bus": 1},
                     "params": {"N": 3, "Z": {"D": [[5.5, 0.0, 0.0], [0.0, 5.5, 0.0], [0.0, 0.0, 5.5]]}}},
                    {"class": "Battery", "id": "DC", "ports": {"vpos": 2, "vneg": 3}, "params": {"E": 128.625, "R": 1.0}}]
      })";

    public:
      /// Every cell starts at its rated voltage, and the currents and orders of the converter are at rest
      TestOutcome sinusoidalState()
      {
        TestStatus success = true;

        constexpr RealT REL_TOL = 1.0e-3;

        const auto system = makeSystem(CASE, state());

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        auto& converter = system->device<ConverterT>("C1");

        success *= system->evaluateResidual() == 0;
        success *= atRest<Variables>(converter, kTol);
        success *= std::ranges::all_of(converter.y(Variables::vc), [](RealT v)
                                       { return v == 32.0; });

        // The rails supply the 144 W of the legs, less the 64 W of the photovoltaic cells
        success *= rowsEqual(converter.y(Variables::idc), {0.625}, kTol);

        success *= system->setAbsoluteTolerance(REL_TOL) == 0;
        success *= rowsEqual(converter.absoluteTolerance(Variables::idc), {8.0 * REL_TOL});
        success *= rowsEqual(converter.absoluteTolerance(Variables::vdq), {62.5 * REL_TOL, 62.5 * REL_TOL});
        success *= rowsEqual(converter.absoluteTolerance(Variables::ibal), {8.0 * REL_TOL});
        success *= std::ranges::all_of(converter.absoluteTolerance(Variables::vc), [](RealT tolerance)
                                       { return isEqual(tolerance, 32.0 * REL_TOL); });

        auto unsupplied                      = state();
        unsupplied["devices"]["C1"]["pess"]  = {8.0};
        success                             *= failsInitialization(CASE, unsupplied);

        return success.report(__func__);
      }

      /// Unequal cells, for each series of the modulation of their supplies
      TestOutcome cells()
      {
        TestStatus success = true;

        for (const RealT fc : {1000.0, 100.0, 16.0})
        {
          auto data                                  = nlohmann::json::parse(CASE);
          data["devices"][0]["params"]["pwm"]["fc"]  = fc;
          const auto system                          = makeSystem(data.dump().c_str(), state());
          success                                   *= system != nullptr;
          if (!success)
          {
            return success.report(__func__);
          }
          auto& converter = system->device<ConverterT>("C1");
          RealT shift     = 0.0;
          for (RealT& v : converter.y(Variables::vc))
          {
            v     += shift;
            shift  = 0.25 - shift;
          }
          converter.y(Variables::ibal)[0]  = 0.5;
          converter.y(Variables::vlow)[2]  = 15.0;
          converter.y(Variables::il)[1]    = 0.75;
          success                         *= jacobianMatchesResidual(*system, 0.0078125, ALPHA, JACOBIAN_TOL);
        }

        return success.report(__func__);
      }

      /// One set of variables for the equal cells of an arm gives the same currents
      TestOutcome grouped()
      {
        TestStatus success = true;

        auto data                                = nlohmann::json::parse(CASE);
        data["devices"][0]["params"]["grouped"]  = true;
        const auto system                        = makeSystem(CASE, state());
        const auto group                         = makeSystem(data.dump().c_str(), state());
        success                                 *= system != nullptr && group != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        auto& converter = system->device<ConverterT>("C1");
        auto& same      = group->device<ConverterT>("C1");
        for (auto* model : {&converter, &same})
        {
          const size_t cells = model->y(Variables::vc).size() / ConverterT::ARMS;
          for (size_t cell = 0; cell < ConverterT::ARMS * cells; cell += cells)
          {
            model->y(Variables::vc)[cell] = 33.0;
          }
          model->y(Variables::i)[0] = 3.0;
        }

        success *= converter.y(Variables::vc).size() == 24;
        success *= same.y(Variables::vc).size() == 18;
        success *= system->evaluateResidual() == 0;
        success *= group->evaluateResidual() == 0;
        for (const Variables variable : {Variables::i, Variables::ic, Variables::n, Variables::vavg, Variables::ibal})
        {
          success *= std::ranges::equal(converter.getResidual(variable), same.getResidual(variable), [](RealT a, RealT b)
                                        { return isEqual(a, b, kTol); });
        }

        return success.report(__func__);
      }

      /// A converter without photovoltaic cells, a cell capacitor, a boost ratio, a storage resistance or a carrier fails verification
      TestOutcome invalidData()
      {
        TestStatus success = true;

        const auto invalid = [](const char* parameter, const nlohmann::json& value)
        {
          auto data                               = nlohmann::json::parse(CASE);
          data["devices"][0]["params"][parameter] = value;
          return makeSystem(data.dump().c_str()) == nullptr;
        };

        success *= invalid("Npv", 0);
        success *= invalid("Csm", 0.0);
        success *= invalid("Vpv", 32.0);
        success *= invalid("Ress", 0.0);
        success *= invalid("pwm", {{"fc", 0.0}, {"injection", false}});

        return success.report(__func__);
      }

    private:
      static constexpr RealT JACOBIAN_TOL = 1.0e-7;

      /// Current 4 into the resistor at a frequency of 4 rad/s
      static nlohmann::json state()
      {
        auto state                  = nlohmann::json::parse(R"({
          "buses": {"2": {"v": [64.0]}, "3": {"v": [-64.0]}},
          "devices": {"C1": {"theta": [0.0], "mdq": [0.375, 0.03125], "ppv": [0.0625], "pess": [0.0], "idq": [4.0, 0.0], "vdq": [22.0, 0.0]},
                      "DC": {"i": [0.625]}}
        })");
        state["frequency"]          = FREQUENCY;
        state["buses"]["1"]["v"]    = balanced(22.0, 0.0);
        state["devices"]["C1"]["i"] = balanced(4.0, 0.0);
        state["devices"]["R1"]["i"] = balanced(-4.0, 0.0);
        return state;
      }
    };
  } // namespace Testing
} // namespace GridKit
