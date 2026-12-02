/**
 * @file ReecbData.hpp
 * @brief Modeling data for optimal power flow REECB electrical controls.
 */

#pragma once

#include <cstddef>

#include <GridKit/Model/OptimalPowerFlow/ComponentData.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace Controller
    {
      /// Parameters for a REECB electrical control
      enum class ReecbParameters : size_t
      {
        mva,    ///< \f$S^\mathrm{base}\f$ REECB component power base [MVA]
        PfFlag, ///< \f$s_\mathrm{pf}\f$ Power-factor control selector
        VFlag,  ///< \f$s_V\f$ Voltage-reference selector under \f$s_Q\f$
        QFlag,  ///< \f$s_Q\f$ Reactive-path selector
        Vdip,   ///< \f$V_\mathrm{dip}\f$ Low-voltage threshold for the voltage-band gate [p.u.]
        Vup,    ///< \f$V_\mathrm{up}\f$ High-voltage threshold for the voltage-band gate [p.u.]
        Qmax,   ///< \f$Q^{\max}\f$ Maximum reactive-power control output [p.u.]
        Qmin,   ///< \f$Q^{\min}\f$ Minimum reactive-power control output [p.u.]
        Vmax,   ///< \f$V^{\max}\f$ Maximum voltage-control output [p.u.]
        Vmin,   ///< \f$V^{\min}\f$ Minimum voltage-control output [p.u.]
        Pmax,   ///< \f$P^{\max}\f$ Maximum active-power order [p.u.]
        Pmin,   ///< \f$P^{\min}\f$ Minimum active-power order [p.u.]
        Imax,   ///< \f$I^{\max}\f$ Maximum converter current [p.u.]
      };

      /// Ports of a REECB electrical control
      enum class ReecbPorts : size_t
      {
        bus, ///< Terminal bus
      };

      /// Signals of a REECB electrical control: those it reads, then the one it gives
      enum class ReecbSignals : size_t
      {
        ipcmd, ///< Active-current command of the converter
        iqcmd, ///< Reactive-current command of the converter
        pe,    ///< Active-power feedback
        qgen,  ///< Reactive-power feedback
        qext,  ///< Volt/VAr reference
      };

      /// Data of a `Reecb`
      template <typename real_type, typename index_type>
      using ReecbData = ComponentData<real_type, index_type, ReecbParameters, ReecbPorts, ReecbSignals>;
    } // namespace Controller
  } // namespace OptimalPowerFlow
} // namespace GridKit
