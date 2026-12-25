/**
 * @file GenrouData.hpp
 * @brief Steady-state data of a round-rotor machine.
 */

#pragma once

#include <cstddef>

#include <GridKit/Model/OptimalPowerFlow/ComponentData.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace PhasorSteadyState
    {
      enum class GenrouParameters : size_t
      {
        Ra,         ///< Winding resistance [p.u.]
        Xd,         ///< Direct-axis synchronous reactance [p.u.]
        Xdpp,       ///< Direct-axis sub-transient reactance [p.u.]
        Xq,         ///< Quadrature-axis synchronous reactance [p.u.]
        Xqpp,       ///< Quadrature-axis sub-transient reactance [p.u.]
        Xl,         ///< Stator leakage reactance [p.u.]
        S10,        ///< Saturation factor at 1.0 p.u. flux
        S12,        ///< Saturation factor at 1.2 p.u. flux
        mva,        ///< Machine base [MVA]
        in_service, ///< Service status
      };

      /// Buses of a round-rotor machine
      enum class GenrouBuses : size_t
      {
        bus, ///< Terminal bus
      };

      /// Signal inputs of a round-rotor machine
      enum class GenrouSignalInputs : size_t
      {
        pmech, ///< Mechanical power on the system base [p.u.]
        efd,   ///< Field voltage [p.u.]
      };

      /// Signal outputs of a round-rotor machine
      enum class GenrouSignalOutputs : size_t
      {
        speed, ///< Speed deviation [p.u.]
      };

      /// Data of a `Genrou`
      template <typename real_type, typename index_type>
      using GenrouData = ComponentData<real_type,
                                       index_type,
                                       GenrouParameters,
                                       GenrouBuses,
                                       GenrouSignalInputs,
                                       GenrouSignalOutputs>;
    } // namespace PhasorSteadyState
  } // namespace OptimalPowerFlow
} // namespace GridKit
