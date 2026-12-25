/**
 * @file IeeestData.hpp
 * @brief Steady-state data for Ieeest.
 */

#pragma once

#include <GridKit/Model/OptimalPowerFlow/ComponentData.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace PhasorSteadyState
    {
      enum class IeeestParameters : size_t
      {
        T6,    ///< \f$T_6\f$ Washout denominator time constant
        Ks,    ///< \f$K_s\f$ Stabilizer gain
        Lsmin, ///< \f$L_s^{\min}\f$ Minimum stabilizer output limit
        Lsmax, ///< \f$L_s^{\max}\f$ Maximum stabilizer output limit
      };

      enum class IeeestBuses : size_t
      {
      };

      enum class IeeestSignalInputs : size_t
      {
        input, ///< Unique ID of the stabilizer input signal
      };

      enum class IeeestSignalOutputs : size_t
      {
        output, ///< Unique ID of the stabilizer output signal
      };

      template <typename real_type, typename index_type>
      using IeeestData = ComponentData<real_type,
                                       index_type,
                                       IeeestParameters,
                                       IeeestBuses,
                                       IeeestSignalInputs,
                                       IeeestSignalOutputs>;
    } // namespace PhasorSteadyState
  } // namespace OptimalPowerFlow
} // namespace GridKit
