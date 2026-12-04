/**
 * @file GasBranchData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for gas branches (pipes).
 */
#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Gas
    {
      /// Parameters for a gas branch
      enum class GasBranchParameters : size_t
      {
        L,      ///< \f$L\f$ Pipe length [m]
        D,      ///< \f$D\f$ Pipe diameter [m]
        lambda, ///< \f$\lambda\f$ Darcy friction factor [-]
        a,      ///< \f$a\f$ Isothermal speed of sound [m/s]
        b1,     ///< \f$b_1\f$ First density coefficient [-]
        b2,     ///< \f$b_2\f$ Second density coefficient [1/Pa]
        dxmax,  ///< \f$\Delta x^{\max}\f$ Maximum segment length [m]
      };

      /// Buses for a gas branch
      enum class GasBranchBuses : size_t
      {
        bus1, ///< \f$p_0\f$ Required Known bus-1 terminal pressure [Pa]
        bus2, ///< \f$p_N\f$ Required Known bus-2 terminal pressure [Pa]
      };

      /// Signal inputs supported for a gas branch
      enum class GasBranchSignalInputs : size_t
      {
      };

      /// Signal outputs supported for a gas branch
      enum class GasBranchSignalOutputs : size_t
      {
      };

      /// Variables able to be monitored for a gas branch
      enum class GasBranchMonitorableVariables : size_t
      {
        q1,       ///< \f$q_1\f$ Terminal mass flow, bus 1, entering bus 1 [kg/s]
        q2,       ///< \f$q_2\f$ Terminal mass flow, bus 2, entering bus 2 [kg/s]
        linepack, ///< \f$m\f$ Gas mass in the pipe [kg]
      };

      /// Initial values for a gas branch
      enum class GasBranchInitialValues : size_t
      {
      };

      /**
       * @brief Contains modeling data for a GasBranch
       *
       * @tparam real_type  Real parameter data type
       * @tparam index_type Integer parameter data type
       */
      template <typename real_type, typename index_type>
      using GasBranchData =
          ComponentData<real_type,
                        index_type,
                        GasBranchParameters,
                        GasBranchBuses,
                        GasBranchSignalInputs,
                        GasBranchSignalOutputs,
                        GasBranchMonitorableVariables,
                        GasBranchInitialValues>;

      /// Type of the manifest of the GasBranch data
      using GasBranchManifest = ComponentManifest<GasBranchParameters,
                                                  GasBranchBuses,
                                                  GasBranchSignalInputs,
                                                  GasBranchSignalOutputs,
                                                  GasBranchMonitorableVariables,
                                                  GasBranchInitialValues>;

      /// Units, symbols and descriptions of the GasBranch data
      inline constexpr GasBranchManifest GAS_BRANCH_MANIFEST{
          .class_name     = "GasBranch",
          .description    = "Isothermal gas pipe between two gas buses",
          .parameters     = {{
              {GasBranchParameters::L, "m", "L", "Pipe length"},
              {GasBranchParameters::D, "m", "D", "Pipe diameter"},
              {GasBranchParameters::lambda, "-", "\\lambda", "Darcy friction factor"},
              {GasBranchParameters::a, "m/s", "a", "Isothermal speed of sound"},
              {GasBranchParameters::b1, "-", "b_1", "First density coefficient"},
              {GasBranchParameters::b2, "1/Pa", "b_2", "Second density coefficient"},
              {GasBranchParameters::dxmax, "m", "\\Delta x^{\\max}", "Maximum segment length"},
          }},
          .buses          = {{
              {GasBranchBuses::bus1, "Required bus-1 terminal"},
              {GasBranchBuses::bus2, "Required bus-2 terminal"},
          }},
          .inputs         = {},
          .outputs        = {},
          .monitors       = {{
              {GasBranchMonitorableVariables::q1, "kg/s", "Terminal mass flow, bus 1"},
              {GasBranchMonitorableVariables::q2, "kg/s", "Terminal mass flow, bus 2"},
              {GasBranchMonitorableVariables::linepack, "kg", "Gas mass in the pipe"},
          }},
          .initial_values = {},
      };

      static_assert(GAS_BRANCH_MANIFEST.complete());
    } // namespace Gas
  } // namespace PhasorDynamics
} // namespace GridKit
