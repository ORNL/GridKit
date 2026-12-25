/**
 * @file SignalData.hpp
 * @brief Data of a signal of the steady state of a PhasorDynamics case.
 */

#pragma once

#include <GridKit/Model/OptimalPowerFlow/ComponentData.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace PhasorDynamics
    {
      /// Data of a `Signal`, which has no parameters
      template <typename real_type, typename index_type>
      using SignalData = ComponentData<real_type, index_type, Utilities::EmptyEnum, Utilities::EmptyEnum>;
    } // namespace PhasorDynamics
  } // namespace OptimalPowerFlow
} // namespace GridKit
