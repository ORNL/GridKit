/**
 * @file ScrxData.hpp
 * @brief Steady-state data for Scrx.
 */

#pragma once

#include <GridKit/Model/OptimalPowerFlow/ComponentData.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace PhasorSteadyState
    {
      enum class ScrxParameters : size_t
      {
        K,       ///< Exciter gain [p.u.]
        Te,      ///< Exciter lag time constant [s]
        Efdmax,  ///< Upper limit before source multiplication [p.u.]
        Efdmin,  ///< Lower limit before source multiplication [p.u.]
        Cswitch, ///< Source selector (0 bus-fed, 1 solid-fed)
      };

      enum class ScrxBuses : size_t
      {
        bus, ///< Terminal bus supplying unconnected voltage inputs
      };

      enum class ScrxSignalInputs : size_t
      {
        ec,   ///< Compensated terminal voltage
        et,   ///< Terminal voltage for the bus-fed source
        vref, ///< Voltage reference initialized by the exciter
        vuel, ///< Under-excitation limiter input
        vs,   ///< Stabilizer input
        voel, ///< Over-excitation limiter input
      };

      enum class ScrxSignalOutputs : size_t
      {
        efd, ///< Field voltage seeded by the machine
      };

      template <typename real_type, typename index_type>
      using ScrxData = ComponentData<real_type,
                                     index_type,
                                     ScrxParameters,
                                     ScrxBuses,
                                     ScrxSignalInputs,
                                     ScrxSignalOutputs>;
    } // namespace PhasorSteadyState
  } // namespace OptimalPowerFlow
} // namespace GridKit
