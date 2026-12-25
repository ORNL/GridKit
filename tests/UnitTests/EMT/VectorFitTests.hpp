/**
 * @file VectorFitTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Residuals, outputs and verification of the EMT VectorFit operator.
 */

#pragma once

#include <array>

#include <GridKit/Model/EMT/Operators/Rational/VectorFit/VectorFitImpl.hpp>

#include "SystemCases.hpp"

namespace GridKit
{
  namespace Testing
  {
    class VectorFitTests : private SystemCases
    {
      using LoadZT     = EMT::LoadZ<RealT, IdxT>;
      using VectorFitT = EMT::VectorFit<RealT, IdxT>;

    public:
      /// Load of impedance 2 + (1 + 0.5j)/(s + 1 - 2j) + (1 - 0.5j)/(s + 1 + 2j) on a single-phase bus
      TestOutcome conjugatePoles()
      {
        TestStatus success = true;

        constexpr const char* CASE = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 1, "kv": 1.0}}],
          "devices": [{"class": "LoadZ", "id": "LD1", "ports": {"bus": 1},
                       "params": {"N": 1, "Z": {"D": [[2.0]], "poles": [[-1.0, 2.0], [-1.0, -2.0]],
                                                "residues": [[[[1.0, 0.5], [1.0, -0.5]]]]}}}]
        })";

        const auto system = makeSystem(CASE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        setLoadVariables(*system);
        auto& load = system->device<LoadZT>("LD1");

        load.y(EMT::LoadZInternalVariables::z)[1] = 0.125;

        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(system->bus("1").getResidual(EMT::BusInternalVariables::v), {-0.5});
        success *= rowsEqual(load.getResidual(EMT::LoadZInternalVariables::i), {0.375});
        success *= rowsEqual(load.getResidual(EMT::LoadZInternalVariables::z), {-1.0, 0.375});
        success *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, kTol);

        return success.report(__func__);
      }

      /// A VectorFit with an unpaired complex pole, a complex residue at a real pole, or dimensions other than those of its load fails verification
      TestOutcome invalidData()
      {
        TestStatus success = true;

        constexpr const char* UNPAIRED = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 1, "kv": 1.0}}],
          "devices": [{"class": "LoadZ", "id": "LD1", "ports": {"bus": 1},
                       "params": {"N": 1, "Z": {"D": [[2.0]], "poles": [[-1.0, 2.0]], "residues": [[[[1.0, 0.5]]]]}}}]
        })";

        constexpr const char* COMPLEX_RESIDUE = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 1, "kv": 1.0}}],
          "devices": [{"class": "LoadZ", "id": "LD1", "ports": {"bus": 1},
                       "params": {"N": 1, "Z": {"D": [[2.0]], "poles": [[-4.0, 0.0]], "residues": [[[[8.0, 1.0]]]]}}}]
        })";

        // The data of an operator give its dimensions, which the load checks
        constexpr const char* MISSHAPED = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 1, "kv": 1.0}}],
          "devices": [{"class": "LoadZ", "id": "LD1", "ports": {"bus": 1},
                       "params": {"N": 1, "Z": {"D": [[2.0, 0.0], [0.0, 2.0]]}}}]
        })";

        constexpr const char* OMITTED = R"({
          "params": {"freq_base": 60.0, "va_base": 1.0e6},
          "buses": [{"number": 1, "class": "Bus", "params": {"N": 1, "kv": 1.0}}],
          "devices": [{"class": "LoadZ", "id": "LD1", "ports": {"bus": 1}, "params": {"N": 1}}]
        })";

        success *= makeSystem(UNPAIRED) == nullptr;
        success *= makeSystem(COMPLEX_RESIDUE) == nullptr;
        success *= makeSystem(MISSHAPED) == nullptr;
        success *= makeSystem(OMITTED) == nullptr;

        return success.report(__func__);
      }

      /// Operator with two outputs of one input, [2; 0] + [0; 0.25] s + [8; 4]/(s + 4)
      TestOutcome evaluate()
      {
        TestStatus success = true;

        EMT::VectorFitData<RealT, IdxT> data;
        data.D        = {{2.0}, {0.0}};
        data.E        = {{0.0}, {0.25}};
        data.poles    = {{-4.0, 0.0}};
        data.residues = {{{{8.0, 0.0}}}, {{{4.0, 0.0}}}};
        const VectorFitT transfer(data);

        success *= transfer.verify().passed();
        success *= transfer.numOutputs() == 2 && transfer.numInputs() == 1 && transfer.size() == 1;
        success *= transfer.usesDerivative(0);

        const std::array<RealT, 1> w{0.25};
        const std::array<RealT, 1> wp{0.125};
        const std::array<RealT, 1> u{-0.5};
        const std::array<RealT, 1> up{2.0};
        std::array<RealT, 1>       f{};

        // The output is added to what the consuming model has written
        std::array<RealT, 2> y{1.0, 1.0};
        transfer.evaluate(w.data(), wp.data(), u.data(), up.data(), f.data(), y.data());
        success *= rowsEqual(f, {-1.625});
        success *= rowsEqual(y, {2.0, 2.5});

        return success.report(__func__);
      }
    };
  } // namespace Testing
} // namespace GridKit
