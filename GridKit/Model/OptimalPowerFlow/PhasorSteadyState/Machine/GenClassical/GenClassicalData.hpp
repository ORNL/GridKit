/**
 * @file GenClassicalData.hpp
 * @brief Steady-state data for GenClassical.
 */

#pragma once

#include <GridKit/Model/OptimalPowerFlow/ComponentData.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace PhasorSteadyState
    {
      enum class GenClassicalParameters : size_t
      {
        Ra,         ///< \f$R_a\f$ Armature resistance
        Xdp,        ///< \f$X'_d\f$ Direct-axis transient reactance
        mva,        ///< \f$S^\mathrm{base}\f$ Component power base
        in_service, ///< Service status
      };

      enum class GenClassicalBuses : size_t
      {
        bus, ///< Unique ID of the connecting bus
      };

      enum class GenClassicalSignalInputs : size_t
      {
        pmech, ///< \f$P_m\f$ Unique ID of the signal providing mechanical power
        efd,   ///< \f$E_{fd}\f$ Unique ID of the signal providing exciter field voltage
      };

      enum class GenClassicalSignalOutputs : size_t
      {
        speed, ///< \f$\omega\f$ Unique ID of the signal receiving speed deviation
      };

      template <typename real_type, typename index_type>
      using GenClassicalData = ComponentData<real_type,
                                             index_type,
                                             GenClassicalParameters,
                                             GenClassicalBuses,
                                             GenClassicalSignalInputs,
                                             GenClassicalSignalOutputs>;
    } // namespace PhasorSteadyState
  } // namespace OptimalPowerFlow
} // namespace GridKit
