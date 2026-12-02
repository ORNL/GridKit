/**
 * @file HygovData.hpp
 * @brief Modeling data for optimal power flow hydro turbine-governors.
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
      /// Parameters for a hydro turbine-governor
      enum class HygovParameters : size_t
      {
        Trate, ///< \f$T^\mathrm{rate}\f$ Governor component power base [MVA]
        Rperm, ///< \f$R_{\mathrm{perm}}\f$ Permanent droop [p.u.]
        Gmax,  ///< \f$G^{\max}\f$ Upper gate response limit [p.u.]
        Gmin,  ///< \f$G^{\min}\f$ Lower gate response limit [p.u.]
        At,    ///< \f$A_t\f$ Turbine gain [p.u.]
        Qnl,   ///< \f$q_{\mathrm{NL}}\f$ No-load flow at nominal head [p.u.]
        Hdam,  ///< \f$H_{\mathrm{dam}}\f$ Head available at dam [p.u.]
        Gv0,   ///< \f$G_V^{(0)}\f$ Gate point 0 [p.u.]
        Gv1,   ///< \f$G_V^{(1)}\f$ Gate point 1 [p.u.]
        Gv2,   ///< \f$G_V^{(2)}\f$ Gate point 2 [p.u.]
        Gv3,   ///< \f$G_V^{(3)}\f$ Gate point 3 [p.u.]
        Gv4,   ///< \f$G_V^{(4)}\f$ Gate point 4 [p.u.]
        Gv5,   ///< \f$G_V^{(5)}\f$ Gate point 5 [p.u.]
        Pgv0,  ///< \f$P_{\mathrm{GV}}^{(0)}\f$ Power point 0 [p.u.]
        Pgv1,  ///< \f$P_{\mathrm{GV}}^{(1)}\f$ Power point 1 [p.u.]
        Pgv2,  ///< \f$P_{\mathrm{GV}}^{(2)}\f$ Power point 2 [p.u.]
        Pgv3,  ///< \f$P_{\mathrm{GV}}^{(3)}\f$ Power point 3 [p.u.]
        Pgv4,  ///< \f$P_{\mathrm{GV}}^{(4)}\f$ Power point 4 [p.u.]
        Pgv5,  ///< \f$P_{\mathrm{GV}}^{(5)}\f$ Power point 5 [p.u.]
      };

      /// Signals of a hydro turbine-governor, which it reads
      enum class HygovSignals : size_t
      {
        pmech, ///< Mechanical power of the machine
      };

      /// Data of a `Hygov`
      template <typename real_type, typename index_type>
      using HygovData = ComponentData<real_type, index_type, HygovParameters, Utilities::EmptyEnum, HygovSignals>;
    } // namespace Governor
  } // namespace OptimalPowerFlow
} // namespace GridKit
