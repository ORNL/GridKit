/**
 * @file GastPtiData.hpp
 * @brief Modeling data for optimal power flow gas turbine-governors.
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
      /// Parameters for a gas turbine-governor
      enum class GastPtiParameters : size_t
      {
        Trate, ///< \f$T^\mathrm{rate}\f$ Governor component power base [MVA]
        At,    ///< \f$A_T\f$ Ambient-temperature load limit [p.u.]
        Vmax,  ///< \f$V^{\max}\f$ Upper valve response limit [p.u.]
        Vmin,  ///< \f$V^{\min}\f$ Lower valve response limit [p.u.]
      };

      /// Signals of a gas turbine-governor, which it reads
      enum class GastPtiSignals : size_t
      {
        pmech, ///< Mechanical power of the machine
      };

      /// Data of a `GastPti`
      template <typename real_type, typename index_type>
      using GastPtiData = ComponentData<real_type, index_type, GastPtiParameters, Utilities::EmptyEnum, GastPtiSignals>;
    } // namespace Governor
  } // namespace OptimalPowerFlow
} // namespace GridKit
