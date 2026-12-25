/**
 * @file Tgov1Data.hpp
 * @brief Steady-state data for Tgov1.
 */

#pragma once

#include <GridKit/Model/OptimalPowerFlow/ComponentData.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace PhasorSteadyState
    {
      enum class Tgov1Parameters : size_t
      {
        Trate, ///< \f$T_\mathrm{rate}\f$ Turbine-rating power base
        R,     ///< \f$R\f$ Permanent droop
        Pvmax, ///< \f$P_v^\mathrm{max}\f$ Maximum valve position
        Pvmin, ///< \f$P_v^\mathrm{min}\f$ Minimum valve position
        Dt,    ///< \f$D_t\f$ Turbine damping coefficient
      };

      enum class Tgov1Buses : size_t
      {
      };

      enum class Tgov1SignalInputs : size_t
      {
        speed, ///< \f$\omega\f$ Optional machine speed-deviation signal ID
        pref,  ///< \f$P_\mathrm{ref}\f$ Optional governor-reference signal ID
      };

      enum class Tgov1SignalOutputs : size_t
      {
        pmech, ///< \f$P_m\f$ Required mechanical-power output signal ID
      };

      template <typename real_type, typename index_type>
      using Tgov1Data = ComponentData<real_type,
                                      index_type,
                                      Tgov1Parameters,
                                      Tgov1Buses,
                                      Tgov1SignalInputs,
                                      Tgov1SignalOutputs>;
    } // namespace PhasorSteadyState
  } // namespace OptimalPowerFlow
} // namespace GridKit
