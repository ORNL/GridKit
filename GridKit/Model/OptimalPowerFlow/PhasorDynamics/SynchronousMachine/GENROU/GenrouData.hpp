/**
 * @file GenrouData.hpp
 * @brief Steady-state data of a round-rotor machine.
 */

#pragma once

#include <cstddef>
#include <map>

#include <GridKit/Model/OptimalPowerFlow/ComponentData.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace PhasorDynamics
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

      enum class GenrouPorts : size_t
      {
        bus,
      };

      enum class GenrouSignals : size_t
      {
        pmech, ///< Mechanical power on the system base [p.u.]
        efd,   ///< Field voltage [p.u.]
        speed, ///< Speed deviation [p.u.]
      };

      template <typename real_type, typename index_type>
      struct GenrouData : ComponentData<real_type, index_type, GenrouParameters, GenrouPorts>
      {
        using Signals = GenrouSignals;

        std::map<Signals, index_type> signals;
      };
    } // namespace PhasorDynamics
  } // namespace OptimalPowerFlow
} // namespace GridKit
