/**
 * @file SystemCases.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Small EMT cases and the helpers that build them.
 */

#pragma once

#include <algorithm>
#include <cstddef>
#include <initializer_list>
#include <limits>
#include <memory>
#include <numbers>
#include <span>
#include <sstream>
#include <stdexcept>

#include <nlohmann/json.hpp>

#include <GridKit/Model/EMT/ComponentLibrary.hpp>
#include <GridKit/Model/EMT/StateJSONParser.hpp>
#include <GridKit/Model/EMT/SystemModel.hpp>
#include <GridKit/Model/EMT/SystemModelData.hpp>
#include <GridKit/Testing/JacobianCheck.hpp>
#include <GridKit/Testing/Testing.hpp>

namespace GridKit
{
  namespace Testing
  {
    /// Cases shared by the EMT tests, and the system of a case at a state
    class SystemCases
    {
    protected:
      using RealT   = double;
      using IdxT    = size_t;
      using SystemT = EMT::SystemModel<RealT, IdxT>;

      /// Operator of gain 0.5 that reads the voltage of a single-phase bus and adds its output to the current balance
      static constexpr const char* ADMITTANCE_CASE = R"({
        "params": {"freq_base": 60.0, "va_base": 1.0e6},
        "buses": [{"number": 1, "class": "Bus", "params": {"N": 1, "kv": 1.0}}],
        "devices": [{"class": "VectorFit", "id": "Y1", "inputs": {"u": 1}, "outputs": {"y": 1}, "params": {"D": [[0.5]]}}]
      })";

      /// Load of impedance 2 + 8/(s + 4) on a single-phase bus of base voltage 1 kV, with a power base of 1 MVA
      static constexpr const char* LOAD_CASE = R"({
        "params": {"freq_base": 60.0, "va_base": 1.0e6},
        "buses": [{"number": 1, "class": "Bus", "params": {"N": 1, "kv": 1.0}}],
        "devices": [{"class": "LoadZ", "id": "LD1", "buses": {"bus": 1},
                     "params": {"N": 1, "Z": {"D": [[2.0]], "poles": [[-4.0, 0.0]], "residues": [[[[8.0, 0.0]]]]}}}]
      })";

      /// Frequency of 4 rad/s [Hz]
      static constexpr RealT FREQUENCY = FOUR<RealT> / (TWO<RealT> * std::numbers::pi_v<RealT>);

      static constexpr RealT ALPHA = 0.5;
      static constexpr RealT kTol  = 1.0e-11;

      /// Round-off from the phase offsets of a balanced sinusoid.
      static constexpr RealT SINUSOID_TOL = 1.0e-15;

      /// Allocate a case, initializing it when a state is supplied.
      static std::unique_ptr<SystemT> makeSystem(const char* case_json, const nlohmann::json& state = nullptr)
      {
        std::istringstream input(case_json);
        auto               data = EMT::parseSystemModelData(input);
        if (!state.is_null())
        {
          EMT::applyState(state, data);
        }
        auto system = std::make_unique<SystemT>(data);
        if (system->allocate() != 0 || (data.has_state && system->initialize() != 0))
        {
          return nullptr;
        }
        return system;
      }

      static bool rejected(const char* case_json)
      {
        return throws<std::invalid_argument>([&]
                                             { makeSystem(case_json); });
      }

      static bool rejectedState(const char* case_json, const nlohmann::json& state)
      {
        std::istringstream input(case_json);
        auto               data = EMT::parseSystemModelData(input);
        return throws<std::invalid_argument>([&]
                                             { EMT::applyState(state, data); });
      }

      static bool failsInitialization(const char* case_json, const nlohmann::json& state)
      {
        std::istringstream input(case_json);
        auto               data = EMT::parseSystemModelData(input);
        EMT::applyState(state, data);
        SystemT system(data);
        return system.allocate() == 0 && system.initialize() != 0;
      }

      /// Nonzero residuals for the load, its impedance operator and the bus.
      static void setLoadVariables(SystemT& system)
      {
        auto& load                                                                     = system.device<EMT::LoadZ<RealT, IdxT>>("LD1");
        system.bus("1").y(EMT::BusInternalVariables::v)[0]                             = 1.0;
        load.y(EMT::LoadZInternalVariables::i)[0]                                      = -0.5;
        load.submodel(EMT::LoadZSubmodels::z).y(EMT::VectorFitInternalVariables::w)[0] = 0.25;
      }

      static bool rowsEqual(std::span<const RealT> rows, std::initializer_list<RealT> expected, RealT tol = std::numeric_limits<RealT>::epsilon())
      {
        return std::ranges::equal(rows, expected, [tol](RealT row, RealT value)
                                  { return isEqual(row, value, tol); });
      }

      /// Peak phasors of phases a, b and c of a balanced sinusoid whose phase a is `re + j im`
      static nlohmann::json balanced(RealT re, RealT im)
      {
        constexpr RealT HALF_SQRT3 = HALF<RealT> * std::numbers::sqrt3_v<RealT>;

        return {{re, im},
                {-HALF<RealT> * re + HALF_SQRT3 * im, -HALF_SQRT3 * re - HALF<RealT> * im},
                {-HALF<RealT> * re - HALF_SQRT3 * im, HALF_SQRT3 * re - HALF<RealT> * im}};
      }
    };
  } // namespace Testing
} // namespace GridKit
