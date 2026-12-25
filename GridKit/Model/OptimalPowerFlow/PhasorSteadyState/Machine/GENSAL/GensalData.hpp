/**
 * @file GensalData.hpp
 * @brief Steady-state data for Gensal.
 */

#pragma once

#include <GridKit/Model/OptimalPowerFlow/ComponentData.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace PhasorSteadyState
    {
      enum class GensalParameters : size_t
      {
        Ra,         ///< \f$R_a\f$ Winding resistance
        Xd,         ///< \f$X_d\f$ Direct axis synchronous reactance
        Xdp,        ///< \f$X'_d\f$ Direct axis transient reactance
        Xq,         ///< \f$X_q\f$ Quadrature axis synchronous reactance
        S10,        ///< \f$S_{10}\f$ Saturation factor at 1.0 pu flux
        S12,        ///< \f$S_{12}\f$ Saturation factor at 1.2 pu flux
        mva,        ///< \f$S_\mathrm{mach}\f$ MVA base of the gensal model
        in_service, ///< Service status
      };

      enum class GensalBuses : size_t
      {
        bus, ///< Unique ID of the connecting bus
      };

      enum class GensalSignalInputs : size_t
      {
        pmech, ///< \f$P_m\f$ Unique ID of the signal providing mechanical power
        efd,   ///< \f$E_{fd}\f$ Unique ID of the signal providing exciter field voltage
      };

      enum class GensalSignalOutputs : size_t
      {
        speed, ///< \f$\omega\f$ Unique ID of the signal receiving speed deviation
      };

      template <typename real_type, typename index_type>
      using GensalData = ComponentData<real_type,
                                       index_type,
                                       GensalParameters,
                                       GensalBuses,
                                       GensalSignalInputs,
                                       GensalSignalOutputs>;
    } // namespace PhasorSteadyState
  } // namespace OptimalPowerFlow
} // namespace GridKit
