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
#include <vector>

#include <nlohmann/json.hpp>

#include <GridKit/Model/EMT/StateJSONParser.hpp>
#include <GridKit/Model/EMT/SystemModel.hpp>
#include <GridKit/Model/EMT/SystemModelData.hpp>
#include <GridKit/Testing/JacobianCheck.hpp>
#include <GridKit/Testing/Testing.hpp>
#include <GridKit/Utilities/Enum.hpp>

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

      /// Machine of unit ratings on a three-phase bus, with its field voltage and mechanical power left out
      static constexpr const char* MACHINE_CASE = R"({
        "params": {"freq_base": 60.0, "va_base": 2.0},
        "buses": [{"number": 1, "class": "Bus", "params": {"N": 3, "kv": 0.001}}],
        "devices": [{"class": "Machine", "id": "M1", "buses": {"bus": 1},
                     "params": {"S": 1.0, "V": 1.0, "f": 60.0, "H": 2.0, "Ll": 0.5, "Lmd": 2.0, "Lmq": 1.0,
                                "Rfd": 0.5, "Llfd": 0.5, "R1d": 1.0, "Ll1d": 0.5, "R1q": 1.0, "Ll1q": 0.5,
                                "R2q": 1.0, "Ll2q": 0.5, "S10": 0.04, "S12": 0.16}}]
      })";

      /// Regca of rating 2 on the system base, on a three-phase bus
      static constexpr const char* REGCA_CASE = R"({
        "params": {"freq_base": 60.0, "va_base": 1.0e3},
        "buses": [{"number": 1, "class": "Bus", "params": {"N": 3, "kv": 1.0}}],
        "devices": [{"class": "Regca", "id": "GEN", "buses": {"bus": 1},
                     "params": {"V": 1000.0, "mva": 0.002, "Tg": 0.5, "TM": 0.5, "Rqmax": 0.125, "Rqmin": -0.125,
                                "Rpmax": 5.0, "IL1": 0.5, "VL0": 0.5, "VL1": 1.0, "VA0": 0.25, "VA1": 1.25,
                                "Vhvmax": 1.25, "Khv": 1.0, "Qmin": -0.5}}]
      })";

      /// Frequency of 4 rad/s [Hz]
      static constexpr RealT FREQUENCY = FOUR<RealT> / (TWO<RealT> * std::numbers::pi_v<RealT>);

      static constexpr RealT ALPHA = 0.5;
      static constexpr RealT kTol  = 1.0e-11;

      /// The phase offsets of a balanced state are not exactly representable. Its rows rest at 2.3e-16 or less
      static constexpr RealT SINUSOID_TOL = 1.0e-15;

      /// The frequency base of a machine raises the round-off of the difference, which passes at 1e-8 and not at 1e-9
      static constexpr RealT MACHINE_TOL = 1.0e-8;

      /// System of the case at the state, or none if it cannot be allocated
      static std::unique_ptr<SystemT> makeSystem(const char* case_json, const char* state_json)
      {
        std::istringstream input(case_json);
        auto               system = std::make_unique<SystemT>(EMT::parseSystemModelData(input));
        if (system->allocate() != 0)
        {
          return nullptr;
        }
        EMT::applyState(nlohmann::json::parse(state_json), *system);
        if (system->initialize() != 0)
        {
          return nullptr;
        }
        return system;
      }

      /// Building the case at the state throws `std::invalid_argument`
      static bool rejected(const char* case_json, const char* state_json)
      {
        try
        {
          makeSystem(case_json, state_json);
        }
        catch (const std::invalid_argument&)
        {
          return true;
        }
        return false;
      }

      /// Each controller variable is scalar. Only the named states are differential.
      template <Utilities::SizedEnum VariableT>
      static std::vector<bool> controllerTags(std::initializer_list<VariableT> states)
      {
        std::vector<bool> tags(Utilities::enum_size<VariableT>(), false);
        for (const auto state : states)
        {
          tags[static_cast<size_t>(state)] = true;
        }
        return tags;
      }

      static bool rowsEqual(std::span<const RealT> rows, std::initializer_list<RealT> expected, RealT tol = std::numeric_limits<RealT>::epsilon())
      {
        return std::ranges::equal(rows, expected, [tol](RealT row, RealT value)
                                  { return isEqual(row, value, tol); });
      }

      /// All internal residuals of the device are zero within `tol`
      template <typename VariablesT, typename DeviceT>
      static bool atRest(DeviceT& device, RealT tol = std::numeric_limits<RealT>::epsilon())
      {
        for (const VariablesT variable : Utilities::enum_values<VariablesT>())
        {
          for (const RealT row : device.getResidual(variable))
          {
            if (!isEqual(row, ZERO<RealT>, tol))
            {
              return false;
            }
          }
        }
        return true;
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
