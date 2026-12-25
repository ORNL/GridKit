/**
 * @file Esdc1aData.hpp
 * @brief Steady-state data for Esdc1a.
 */

#pragma once

#include <GridKit/Model/OptimalPowerFlow/ComponentData.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace PhasorSteadyState
    {
      enum class Esdc1aParameters : size_t
      {
        Ka,     ///< \f$K_A\f$ Voltage-regulator gain [p.u.]
        Vrmax,  ///< \f$V_R^{\max}\f$ Maximum voltage-regulator output [p.u.]
        Vrmin,  ///< \f$V_R^{\min}\f$ Minimum voltage-regulator output [p.u.]
        Ke,     ///< \f$K_E\f$ Exciter constant [p.u.]
        Spdmlt, ///< \f$s_{\mathrm{spd}}\f$ Field-voltage speed-multiplier flag [boolean]
        E1,     ///< \f$E_1\f$ First saturation voltage point [p.u.]
        Se1,    ///< \f$S_E(E_1)\f$ Saturation coefficient at \f$E_1\f$ [p.u.]
        E2,     ///< \f$E_2\f$ Second saturation voltage point [p.u.]
        Se2,    ///< \f$S_E(E_2)\f$ Saturation coefficient at \f$E_2\f$ [p.u.]
        UEL,    ///< \f$I_{\mathrm{UEL}}\f$ UEL input-routing selector [integer]
        exclim, ///< \f$s_{\mathrm{lim}}\f$ Exciter field-voltage-state lower-limit flag [boolean]
      };

      enum class Esdc1aBuses : size_t
      {
        bus, ///< \f$V_{\mathrm{r}},V_{\mathrm{i}}\f$ Required Known terminal-bus voltage [p.u.]
      };

      enum class Esdc1aSignalInputs : size_t
      {
        speed, ///< \f$\omega\f$ Known machine speed-deviation input [p.u.]; required when \f$s_{\mathrm{spd}}=1\f$
        vref,  ///< \f$V_{\mathrm{ref}}\f$ Optional Unknown voltage-reference input [p.u.]
        vs,    ///< \f$V_S\f$ Optional Known stabilizer input [p.u.]
        vuel,  ///< \f$V_{\mathrm{UEL}}\f$ Optional Known UEL input [p.u.]
      };

      enum class Esdc1aSignalOutputs : size_t
      {
        efd, ///< \f$E_{\mathrm{fd}}\f$ Required Known field-voltage output [p.u.]
      };

      template <typename real_type, typename index_type>
      using Esdc1aData = ComponentData<real_type,
                                       index_type,
                                       Esdc1aParameters,
                                       Esdc1aBuses,
                                       Esdc1aSignalInputs,
                                       Esdc1aSignalOutputs>;
    } // namespace PhasorSteadyState
  } // namespace OptimalPowerFlow
} // namespace GridKit
