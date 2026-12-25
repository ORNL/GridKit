/**
 * @file RepcaData.hpp
 * @brief Steady-state data for Repca.
 */

#pragma once

#include <GridKit/Model/OptimalPowerFlow/ComponentData.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace PhasorSteadyState
    {
      enum class RepcaParameters : size_t
      {
        mva,       ///< \f$S^\mathrm{base}\f$ Component power base [MVA]
        VcompFlag, ///< \f$s_\mathrm{comp}\f$ Voltage-compensation selector [boolean]
        RefFlag,   ///< \f$s_\mathrm{ref}\f$ Reactive-loop reference selector [boolean]
        Freqflag,  ///< \f$s_\mathrm{freq}\f$ Active-power output selector [boolean]
        Rc,        ///< \f$R_c\f$ Line-drop resistance on component base [p.u.]
        Xc,        ///< \f$X_c\f$ Line-drop reactance on component base [p.u.]
        Kc,        ///< \f$K_c\f$ Reactive-current compensation gain [p.u.]
        dbdlow,    ///< \f$D_\mathrm{bd1}\f$ Lower reactive-loop deadband threshold [p.u.]
        dbdupper,  ///< \f$D_\mathrm{bd2}\f$ Upper reactive-loop deadband threshold [p.u.]
        emax,      ///< \f$e^{\max}\f$ Maximum reactive-loop error [p.u.]
        emin,      ///< \f$e^{\min}\f$ Minimum reactive-loop error [p.u.]
        Qmax,      ///< \f$Q^{\max}\f$ Maximum reactive-power command on component base [p.u.]
        Qmin,      ///< \f$Q^{\min}\f$ Minimum reactive-power command on component base [p.u.]
        fdbd1,     ///< \f$D_\mathrm{bd1}^{f}\f$ Lower frequency-error deadband threshold [p.u.]
        fdbd2,     ///< \f$D_\mathrm{bd2}^{f}\f$ Upper frequency-error deadband threshold [p.u.]
        femax,     ///< \f$e_P^{\max}\f$ Maximum active-power error [p.u.]
        femin,     ///< \f$e_P^{\min}\f$ Minimum active-power error [p.u.]
        Pmax,      ///< \f$P^{\max}\f$ Maximum active-power command on component base [p.u.]
        Pmin,      ///< \f$P^{\min}\f$ Minimum active-power command on component base [p.u.]
      };

      enum class RepcaBuses : size_t
      {
        bus, ///< \f$V_\mathrm{r},V_\mathrm{i}\f$ Required Known regulated-bus voltage [p.u.]
      };

      enum class RepcaSignalInputs : size_t
      {
        ir,      ///< \f$I_\mathrm{r}\f$ Required Known branch-current real input on system base [p.u.]
        ii,      ///< \f$I_\mathrm{i}\f$ Required Known branch-current imaginary input on system base [p.u.]
        p,       ///< \f$P\f$ Required Known branch active-power input on system base [p.u.]
        q,       ///< \f$Q\f$ Required Known branch reactive-power input on system base [p.u.]
        freq,    ///< \f$f\f$ Optional Known frequency input [p.u.]
        vref,    ///< \f$V^\mathrm{ref}\f$ Optional Unknown voltage-reference input [p.u.]
        pref,    ///< \f$P_\mathrm{plant}^\mathrm{ref}\f$ Optional Unknown plant active-power reference on system base [p.u.]
        qref,    ///< \f$Q^\mathrm{ref}\f$ Optional Unknown reactive-power reference on system base [p.u.]
        freqref, ///< \f$f^\mathrm{ref}\f$ Optional Unknown frequency-reference input [p.u.]
      };

      enum class RepcaSignalOutputs : size_t
      {
        qext, ///< \f$Q^\mathrm{ext}\f$ Optional Known reactive-power command output on system base [p.u.]
        pext, ///< \f$P^\mathrm{ext}\f$ Optional Known active-power command output on system base [p.u.]
      };

      template <typename real_type, typename index_type>
      using RepcaData = ComponentData<real_type,
                                      index_type,
                                      RepcaParameters,
                                      RepcaBuses,
                                      RepcaSignalInputs,
                                      RepcaSignalOutputs>;
    } // namespace PhasorSteadyState
  } // namespace OptimalPowerFlow
} // namespace GridKit
