/**
 * @file Ieeet1Data.hpp
 * @brief Modeling data for optimal power flow IEEE Type 1 exciters.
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
      /// Parameters for an IEEE Type 1 exciter
      enum class Ieeet1Parameters : size_t
      {
        Ka,    ///< \f$K_A\f$ Coefficient for voltage regulation [p.u.]
        Ke,    ///< \f$K_E\f$ Exciter field resistance line slope margin [p.u.]
        Vrmin, ///< \f$V_R^{\min}\f$ Lower limit to voltage regulation [p.u.]
        Vrmax, ///< \f$V_R^{\max}\f$ Upper limit to voltage regulation [p.u.]
        E1,    ///< \f$E_1\f$ Saturation parameter [p.u.]
        E2,    ///< \f$E_2\f$ Saturation parameter [p.u.]
        Se1,   ///< \f$S_1\f$ Saturation parameter [p.u.]
        Se2,   ///< \f$S_2\f$ Saturation parameter [p.u.]
      };

      /// Ports of an IEEE Type 1 exciter
      enum class Ieeet1Ports : size_t
      {
        bus, ///< Terminal bus
      };

      /// Signals of an IEEE Type 1 exciter, which it reads
      enum class Ieeet1Signals : size_t
      {
        efd, ///< Field voltage of the machine
      };

      /// Data of an `Ieeet1`
      template <typename real_type, typename index_type>
      using Ieeet1Data = ComponentData<real_type, index_type, Ieeet1Parameters, Ieeet1Ports, Ieeet1Signals>;
    } // namespace Exciter
  } // namespace OptimalPowerFlow
} // namespace GridKit
