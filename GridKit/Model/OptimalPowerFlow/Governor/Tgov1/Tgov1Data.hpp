/**
 * @file Tgov1Data.hpp
 * @brief Modeling data for optimal power flow steam turbine-governors.
 */

#pragma once

#include <cstddef>

#include <GridKit/Model/OptimalPowerFlow/ComponentData.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace Governor
    {
      /// Parameters for a steam turbine-governor
      enum class Tgov1Parameters : size_t
      {
        Trate, ///< \f$T_\mathrm{rate}\f$ Governor component power base [MVA]
        R,     ///< \f$R\f$ Permanent droop [p.u.]
        Pvmax, ///< \f$P_\mathrm{v}^{\max}\f$ Maximum valve position [p.u.]
        Pvmin, ///< \f$P_\mathrm{v}^{\min}\f$ Minimum valve position [p.u.]
      };

      /// Signals of a steam turbine-governor, which it reads
      enum class Tgov1Signals : size_t
      {
        pmech, ///< Mechanical power of the machine
      };

      /// Data of a `Tgov1`
      template <typename real_type, typename index_type>
      using Tgov1Data = ComponentData<real_type, index_type, Tgov1Parameters, Utilities::EmptyEnum, Tgov1Signals>;
    } // namespace Governor
  } // namespace OptimalPowerFlow
} // namespace GridKit
