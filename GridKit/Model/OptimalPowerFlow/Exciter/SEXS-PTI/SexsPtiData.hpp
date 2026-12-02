/**
 * @file SexsPtiData.hpp
 * @brief Modeling data for optimal power flow SEXS-PTI exciters.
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
      /// Parameters for a SEXS-PTI exciter
      enum class SexsPtiParameters : size_t
      {
        K,      ///< \f$K\f$ Voltage regulator gain [p.u.]
        Efdmax, ///< \f$E_{\mathrm{fd}}^{\max}\f$ Maximum excitation output [p.u.]
        Efdmin, ///< \f$E_{\mathrm{fd}}^{\min}\f$ Minimum excitation output [p.u.]
      };

      /// Ports of a SEXS-PTI exciter
      enum class SexsPtiPorts : size_t
      {
        bus, ///< Terminal bus
      };

      /// Signals of a SEXS-PTI exciter, which it reads
      enum class SexsPtiSignals : size_t
      {
        efd, ///< Field voltage of the machine
      };

      /// Data of a `SexsPti`
      template <typename real_type, typename index_type>
      using SexsPtiData = ComponentData<real_type, index_type, SexsPtiParameters, SexsPtiPorts, SexsPtiSignals>;
    } // namespace Exciter
  } // namespace OptimalPowerFlow
} // namespace GridKit
