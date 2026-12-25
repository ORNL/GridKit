/**
 * @file RegcaData.hpp
 * @brief Steady-state data for Regca.
 */

#pragma once

#include <GridKit/Model/OptimalPowerFlow/ComponentData.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace PhasorSteadyState
    {
      enum class RegcaParameters : size_t
      {
        mva,        ///< REGCA component power base
        sL,         ///< LVPL switch, 0 or 1
        IL1,        ///< LVPL upper-current ceiling
        VL0,        ///< LVPL zero-crossing voltage
        VL1,        ///< LVPL upper breakpoint voltage
        VA0,        ///< LVACM lower breakpoint voltage
        VA1,        ///< LVACM upper breakpoint voltage
        Vhvmax,     ///< Terminal-voltage ceiling for HV reactive management
        in_service, ///< Service status
      };

      enum class RegcaBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      enum class RegcaSignalInputs : size_t
      {
        ipcmd, ///< Optional active-current command signal ID
        iqcmd, ///< Optional reactive-current command signal ID
      };

      enum class RegcaSignalOutputs : size_t
      {
        ir,      ///< Optional terminal-current real-component output signal ID
        ii,      ///< Optional terminal-current imaginary-component output signal ID
        pbranch, ///< Optional branch active-power output signal ID
        qbranch, ///< Optional branch reactive-power output signal ID
      };

      template <typename real_type, typename index_type>
      using RegcaData = ComponentData<real_type,
                                      index_type,
                                      RegcaParameters,
                                      RegcaBuses,
                                      RegcaSignalInputs,
                                      RegcaSignalOutputs>;
    } // namespace PhasorSteadyState
  } // namespace OptimalPowerFlow
} // namespace GridKit
