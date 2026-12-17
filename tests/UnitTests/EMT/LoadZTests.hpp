/**
 * @file LoadZTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Residual and Jacobian of the EMT impedance load.
 */

#pragma once

#include "SystemCases.hpp"

namespace GridKit
{
  namespace Testing
  {
    class LoadZTests : private SystemCases
    {
      using LoadZT = EMT::LoadZ<RealT, IdxT>;

    public:
      /// Load of impedance 2 + 8/(s + 4) on a single-phase bus
      TestOutcome residual()
      {
        TestStatus success = true;

        const auto system = makeSystem(LOAD_CASE);

        success *= system != nullptr;
        if (!success)
        {
          return success.report(__func__);
        }

        setLoadVariables(*system);
        auto& load = system->device<LoadZT>("LD1");

        success *= system->evaluateResidual() == 0;
        success *= rowsEqual(system->bus("1").getResidual(EMT::BusInternalVariables::v), {-0.5});
        success *= rowsEqual(load.getResidual(EMT::LoadZInternalVariables::i), {2.0});
        success *= rowsEqual(load.submodel(EMT::LoadZSubmodels::z).getResidual(EMT::VectorFitInternalVariables::w), {-1.5});
        success *= jacobianMatchesResidual(*system, ZERO<RealT>, ALPHA, kTol);

        return success.report(__func__);
      }
    };
  } // namespace Testing
} // namespace GridKit
