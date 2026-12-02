/**
 * @file Esdc1aData.hpp
 * @brief Modeling data for optimal power flow IEEE Type DC1A exciters.
 */

#pragma once

#include <cstddef>

#include <GridKit/Model/OptimalPowerFlow/ComponentData.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace Exciter
    {
      /// Parameters for an IEEE Type DC1A exciter
      enum class Esdc1aParameters : size_t
      {
        Ka,     ///< \f$K_A\f$ Voltage-regulator gain [p.u.]
        Ke,     ///< \f$K_E\f$ Exciter field resistance line slope margin [p.u.]
        Vrmin,  ///< \f$V_R^{\min}\f$ Minimum voltage-regulator output [p.u.]
        Vrmax,  ///< \f$V_R^{\max}\f$ Maximum voltage-regulator output [p.u.]
        E1,     ///< \f$E_1\f$ First saturation voltage point [p.u.]
        E2,     ///< \f$E_2\f$ Second saturation voltage point [p.u.]
        Se1,    ///< \f$S_E(E_1)\f$ Saturation coefficient at \f$E_1\f$ [p.u.]
        Se2,    ///< \f$S_E(E_2)\f$ Saturation coefficient at \f$E_2\f$ [p.u.]
        UEL,    ///< \f$I_{\mathrm{uel}}\f$ Under-excitation limiter input-routing selector
        exclim, ///< \f$s_{\mathrm{lim}}\f$ Exciter field-voltage lower-limit flag
      };

      /// Ports of an IEEE Type DC1A exciter
      enum class Esdc1aPorts : size_t
      {
        bus, ///< Terminal bus
      };

      /// Signals of an IEEE Type DC1A exciter, which it reads
      enum class Esdc1aSignals : size_t
      {
        efd, ///< Field voltage of the machine
      };

      /// Data of an `Esdc1a`
      template <typename real_type, typename index_type>
      using Esdc1aData = ComponentData<real_type, index_type, Esdc1aParameters, Esdc1aPorts, Esdc1aSignals>;
    } // namespace Exciter
  } // namespace OptimalPowerFlow
} // namespace GridKit
