/**
 * @file Wt1tData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the WT1T drive-train model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the WT1T drive-train model.
      enum class Wt1tParameters : size_t
      {
        Trate,  ///< \f$P^\mathrm{rate}\f$ Turbine rating
        H,      ///< \f$H\f$ Total inertia constant
        Damp,   ///< \f$D\f$ Damping factor of the one-mass model
        Htfrac, ///< \f$h_t\f$ Turbine inertia fraction
        Freq1,  ///< \f$f_1\f$ First shaft torsional resonant frequency
        DShaft, ///< \f$D_\mathrm{shaft}\f$ Shaft damping factor
      };

      /// Buses for the WT1T drive-train model.
      enum class Wt1tBuses : size_t
      {
      };

      /// Signal inputs for the WT1T drive-train model.
      enum class Wt1tSignalInputs : size_t
      {
        pmech, ///< Optional mechanical power signal ID
        pelec, ///< Required electrical power signal ID
      };

      /// Signal outputs for the WT1T drive-train model.
      enum class Wt1tSignalOutputs : size_t
      {
        speedt, ///< Optional turbine speed deviation signal ID
        speedg, ///< Optional generator speed deviation signal ID
      };

      /// Variables available through the monitor interface.
      enum class Wt1tMonitorableVariables : size_t
      {
        speedt, ///< Turbine speed deviation
        speedg, ///< Generator speed deviation
        twist,  ///< Shaft angle
        deltag, ///< Generator angle deviation
      };

      /// Initial values for the WT1T drive-train model.
      enum class Wt1tInitialValues : size_t
      {
        speedt, ///< Turbine speed deviation
        speedg, ///< Generator speed deviation
        pelec,  ///< Electrical power
        pmech,  ///< Mechanical power
      };

      /**
       * @brief Model data for WT1T: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Wt1t
       */
      template <typename real_type, typename index_type>
      using Wt1tData =
          ComponentData<real_type,
                        index_type,
                        Wt1tParameters,
                        Wt1tBuses,
                        Wt1tSignalInputs,
                        Wt1tSignalOutputs,
                        Wt1tMonitorableVariables,
                        Wt1tInitialValues>;

      /// Type of the manifest of the WT1T data
      using Wt1tManifest = ComponentManifest<Wt1tParameters,
                                             Wt1tBuses,
                                             Wt1tSignalInputs,
                                             Wt1tSignalOutputs,
                                             Wt1tMonitorableVariables,
                                             Wt1tInitialValues>;

      /// Units, symbols and descriptions of the WT1T data
      inline constexpr Wt1tManifest WT1T_MANIFEST{
          .class_name     = "Wt1t",
          .description    = "Drive-train model of type 1 and type 2 wind turbines",
          .parameters     = {{
              {Wt1tParameters::Trate, "MW", "P^\\mathrm{rate}", "Turbine rating"},
              {Wt1tParameters::H, "s", "H", "Total inertia constant"},
              {Wt1tParameters::Damp, "p.u.", "D", "Damping factor of the one-mass model"},
              {Wt1tParameters::Htfrac, "p.u.", "h_t", "Turbine inertia fraction"},
              {Wt1tParameters::Freq1, "Hz", "f_1", "First shaft torsional resonant frequency"},
              {Wt1tParameters::DShaft, "p.u.", "D_\\mathrm{shaft}", "Shaft damping factor"},
          }},
          .buses          = {},
          .inputs         = {{
              {Wt1tSignalInputs::pmech, "Mechanical power, system base"},
              {Wt1tSignalInputs::pelec, "Electrical power, system base"},
          }},
          .outputs        = {{
              {Wt1tSignalOutputs::speedt, "Turbine speed deviation"},
              {Wt1tSignalOutputs::speedg, "Generator speed deviation"},
          }},
          .monitors       = {{
              {Wt1tMonitorableVariables::speedt, "p.u.", "Turbine speed deviation"},
              {Wt1tMonitorableVariables::speedg, "p.u.", "Generator speed deviation"},
              {Wt1tMonitorableVariables::twist, "rad", "Shaft angle"},
              {Wt1tMonitorableVariables::deltag, "rad", "Generator angle deviation"},
          }},
          .initial_values = {{
              {Wt1tInitialValues::speedt, "p.u.", "Turbine speed deviation"},
              {Wt1tInitialValues::speedg, "p.u.", "Generator speed deviation"},
              {Wt1tInitialValues::pelec, "p.u.", "Electrical power"},
              {Wt1tInitialValues::pmech, "p.u.", "Mechanical power"},
          }},
      };

      static_assert(WT1T_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
