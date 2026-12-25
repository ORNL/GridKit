/**
 * @file GastPtiData.hpp
 * @brief Steady-state data for GastPti.
 */

#pragma once

#include <GridKit/Model/OptimalPowerFlow/ComponentData.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace PhasorSteadyState
    {
      enum class GastPtiParameters : size_t
      {
        R,     ///< \f$R\f$ Speed-deviation droop per component-power deviation [p.u.]
        At,    ///< \f$A_T\f$ Ambient-temperature load limit on component base [p.u.]
        Kt,    ///< \f$K_T\f$ Exhaust-temperature feedback gain [p.u.]
        Vmax,  ///< \f$V^{\max}\f$ Configured upper valve limit on component base [p.u.]
        Vmin,  ///< \f$V^{\min}\f$ Configured lower valve limit on component base [p.u.]
        Dturb, ///< \f$D^\mathrm{turb}\f$ Component-base power per speed deviation [p.u.]
        Trate, ///< \f$T^\mathrm{rate}\f$ MW rating defining the component base [MW]
      };

      enum class GastPtiBuses : size_t
      {
      };

      enum class GastPtiSignalInputs : size_t
      {
        speed, ///< \f$\omega\f$ Optional Known machine speed-deviation input [p.u.]
        pref,  ///< \f$P^\mathrm{ref}\f$ Optional Unknown load-reference input on system base [p.u.]
      };

      enum class GastPtiSignalOutputs : size_t
      {
        pmech, ///< \f$P_{\text{m}}\f$ Required Known mechanical-power output on system base [p.u.]
      };

      template <typename real_type, typename index_type>
      using GastPtiData = ComponentData<real_type,
                                        index_type,
                                        GastPtiParameters,
                                        GastPtiBuses,
                                        GastPtiSignalInputs,
                                        GastPtiSignalOutputs>;
    } // namespace PhasorSteadyState
  } // namespace OptimalPowerFlow
} // namespace GridKit
