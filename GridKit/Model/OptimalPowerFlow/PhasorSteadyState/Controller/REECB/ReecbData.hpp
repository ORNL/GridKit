/**
 * @file ReecbData.hpp
 * @brief Steady-state data for Reecb.
 */

#pragma once

#include <GridKit/Model/OptimalPowerFlow/ComponentData.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace PhasorSteadyState
    {
      enum class ReecbParameters : size_t
      {
        mva,    ///< \f$S^\mathrm{base}\f$ Component power base [MVA]
        PfFlag, ///< \f$s_\mathrm{pf}\f$ Power-factor control selector: true = power-factor control, false = reactive-power control [boolean]
        VFlag,  ///< \f$s_V\f$ Voltage-reference selector under \f$s_Q=1\f$: true = cascaded Q-PI voltage command, false = direct external voltage reference [boolean]
        QFlag,  ///< \f$s_Q\f$ Reactive-path selector: true = Volt/VAr PI control, false = reactive-current lag [boolean]
        Pqflag, ///< \f$s_\mathrm{pq}\f$ Converter current-priority selector: true = P priority, false = Q priority [boolean]
        Vref0,  ///< \f$V^\mathrm{ref}\f$ Reactive-current-injection voltage reference [p.u.]
        dbd1,   ///< \f$D_1^\mathrm{db}\f$ Lower voltage-error deadband threshold [p.u.]
        dbd2,   ///< \f$D_2^\mathrm{db}\f$ Upper voltage-error deadband threshold [p.u.]
        kqv,    ///< \f$K_\mathrm{qv}\f$ Reactive-current injection gain [p.u.]
        Iql1,   ///< \f$I_{q,\mathrm{inj}}^\min\f$ Minimum reactive-current injection on component base [p.u.]
        Iqh1,   ///< \f$I_{q,\mathrm{inj}}^\max\f$ Maximum reactive-current injection on component base [p.u.]
        Qmax,   ///< \f$Q^\max\f$ Maximum reactive-power control output on component base [p.u.]
        Qmin,   ///< \f$Q^\min\f$ Minimum reactive-power control output on component base [p.u.]
        Vmax,   ///< \f$V^\max\f$ Maximum voltage-control output [p.u.]
        Vmin,   ///< \f$V^\min\f$ Minimum voltage-control output [p.u.]
        Pmax,   ///< \f$P^\max\f$ Maximum active-power order limit on component base [p.u.]
        Pmin,   ///< \f$P^\min\f$ Minimum active-power order limit on component base [p.u.]
        Imax,   ///< \f$I^\max\f$ Maximum converter current on component base [p.u.]
      };

      enum class ReecbBuses : size_t
      {
        bus, ///< \f$V_\mathrm{r},V_\mathrm{i}\f$ Required Known terminal-bus voltage [p.u.]
      };

      enum class ReecbSignalInputs : size_t
      {
        pe,     ///< \f$P_e\f$ Optional Known active-power feedback input on system base [p.u.]
        qgen,   ///< \f$Q^\mathrm{gen}\f$ Optional Known reactive-power feedback input on system base [p.u.]
        qext,   ///< \f$Q^\mathrm{ext}\f$ Optional Unknown Volt/VAr reference input: system-base reactive power [p.u.], or the terminal-voltage reference [p.u.] when \f$s_Q=1\f$ and \f$s_V=0\f$
        pfaref, ///< \f$\phi^\mathrm{ref}\f$ Optional Unknown power-factor angle-reference input [rad]
        pref,   ///< \f$P^\mathrm{ref}\f$ Optional Unknown active-power reference input on system base [p.u.]
      };

      enum class ReecbSignalOutputs : size_t
      {
        iqcmd, ///< \f$I_q^\mathrm{cmd}\f$ Optional Known reactive-current command output on system base [p.u.]
        ipcmd, ///< \f$I_p^\mathrm{cmd}\f$ Optional Known active-current command output on system base [p.u.]
      };

      template <typename real_type, typename index_type>
      using ReecbData = ComponentData<real_type,
                                      index_type,
                                      ReecbParameters,
                                      ReecbBuses,
                                      ReecbSignalInputs,
                                      ReecbSignalOutputs>;
    } // namespace PhasorSteadyState
  } // namespace OptimalPowerFlow
} // namespace GridKit
