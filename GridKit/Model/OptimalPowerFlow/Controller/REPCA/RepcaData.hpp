/**
 * @file RepcaData.hpp
 * @brief Modeling data for optimal power flow REPCA plant controls.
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
      /// Parameters for a REPCA plant control
      enum class RepcaParameters : size_t
      {
        mva,       ///< \f$S^\mathrm{base}\f$ REPCA component power base [MVA]
        VcompFlag, ///< \f$s_\mathrm{comp}\f$ Voltage-compensation selector
        RefFlag,   ///< \f$s_\mathrm{ref}\f$ Reactive-loop reference selector
        Rc,        ///< \f$R_c\f$ Line-drop compensation resistance [p.u.]
        Xc,        ///< \f$X_c\f$ Line-drop compensation reactance [p.u.]
        Kc,        ///< \f$K_c\f$ Reactive-current compensation gain [p.u.]
        dbdlow,    ///< \f$D_\mathrm{bd1}\f$ Lower reactive-loop deadband threshold [p.u.]
        dbdupper,  ///< \f$D_\mathrm{bd2}\f$ Upper reactive-loop deadband threshold [p.u.]
        Qmax,      ///< \f$Q^{\max}\f$ Maximum reactive-power command [p.u.]
        Qmin,      ///< \f$Q^{\min}\f$ Minimum reactive-power command [p.u.]
        Pmax,      ///< \f$P^{\max}\f$ Maximum active-power command [p.u.]
        Pmin,      ///< \f$P^{\min}\f$ Minimum active-power command [p.u.]
      };

      /// Ports of a REPCA plant control
      enum class RepcaPorts : size_t
      {
        bus, ///< Regulated bus
      };

      /// Signals of a REPCA plant control, which it reads
      enum class RepcaSignals : size_t
      {
        ir,   ///< Branch real current
        ii,   ///< Branch imaginary current
        p,    ///< Branch active power
        q,    ///< Branch reactive power
        qext, ///< Volt/VAr reference of the electrical control
      };

      /// Data of a `Repca`
      template <typename real_type, typename index_type>
      using RepcaData = ComponentData<real_type, index_type, RepcaParameters, RepcaPorts, RepcaSignals>;
    } // namespace Controller
  } // namespace OptimalPowerFlow
} // namespace GridKit
