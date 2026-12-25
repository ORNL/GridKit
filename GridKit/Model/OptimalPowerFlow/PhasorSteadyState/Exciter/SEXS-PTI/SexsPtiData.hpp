/**
 * @file SexsPtiData.hpp
 * @brief Steady-state data for SexsPti.
 */

#pragma once

#include <GridKit/Model/OptimalPowerFlow/ComponentData.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace PhasorSteadyState
    {
      enum class SexsPtiParameters : size_t
      {
        K,      ///< Voltage regulator gain
        Efdmax, ///< Maximum excitation output
        Efdmin, ///< Minimum excitation output
      };

      enum class SexsPtiBuses : size_t
      {
        bus, ///< Unique ID of the terminal bus
      };

      enum class SexsPtiSignalInputs : size_t
      {
        vref, ///< Unique ID of the optional voltage reference signal
        vs,   ///< Unique ID of the optional stabilizer output signal
        vuel, ///< Unique ID of the optional under-excitation limiter signal
        voel, ///< Unique ID of the optional over-excitation limiter signal
      };

      enum class SexsPtiSignalOutputs : size_t
      {
        efd, ///< Unique ID of the output efd signal
      };

      template <typename real_type, typename index_type>
      using SexsPtiData = ComponentData<real_type,
                                        index_type,
                                        SexsPtiParameters,
                                        SexsPtiBuses,
                                        SexsPtiSignalInputs,
                                        SexsPtiSignalOutputs>;
    } // namespace PhasorSteadyState
  } // namespace OptimalPowerFlow
} // namespace GridKit
