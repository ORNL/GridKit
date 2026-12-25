/**
 * @file Ieeet1Data.hpp
 * @brief Steady-state data for Ieeet1.
 */

#pragma once

#include <GridKit/Model/OptimalPowerFlow/ComponentData.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace PhasorSteadyState
    {
      enum class Ieeet1Parameters : size_t
      {
        Ka,      ///< Coefficient for voltage regulation
        Ke,      ///< Coefficient for excitation system
        Vrmin,   ///< LL to voltage regulation
        Vrmax,   ///< HH to voltage regulation
        E1,      ///< Saturation parameter
        E2,      ///< Saturation parameter
        Se1,     ///< Saturation parameter
        Se2,     ///< Saturation parameter
        Ispdlim, ///< Speed limit flag indicator
      };

      enum class Ieeet1Buses : size_t
      {
        bus, ///< Unique ID of the terminal bus
      };

      enum class Ieeet1SignalInputs : size_t
      {
        speed, ///< Unique ID of the generator speed signal
        vref,  ///< Unique ID of the voltage reference signal (optional)
        vs,    ///< Unique ID of the stabilizer output signal (optional)
        vuel,  ///< Unique ID of the under-excitation limiter signal (optional)
        voel,  ///< Unique ID of the over-excitation limiter signal (optional)
      };

      enum class Ieeet1SignalOutputs : size_t
      {
        efd, ///< Unique ID of the output efd signal
      };

      template <typename real_type, typename index_type>
      using Ieeet1Data = ComponentData<real_type,
                                       index_type,
                                       Ieeet1Parameters,
                                       Ieeet1Buses,
                                       Ieeet1SignalInputs,
                                       Ieeet1SignalOutputs>;
    } // namespace PhasorSteadyState
  } // namespace OptimalPowerFlow
} // namespace GridKit
