/**
 * @file Wt3tData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the WT3T drive-train model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the WT3T drive-train model.
      enum class Wt3tParameters : size_t
      {
        mva,    ///< \f$S^\mathrm{base}\f$ Component power base
        VW,     ///< \f$V_W\f$ Initial wind speed
        H,      ///< \f$H\f$ Total inertia
        Damp,   ///< \f$D\f$ Damping factor of the one-mass model
        Kaero,  ///< \f$K_\mathrm{aero}\f$ Aerodynamic gain factor
        Theta2, ///< \f$\theta_2\f$ Blade pitch at twice the rated wind speed
        Htfrac, ///< \f$H_t^\mathrm{frac}\f$ Turbine inertia fraction
        Freq1,  ///< \f$F_1\f$ First shaft torsional resonant frequency
        DShaft, ///< \f$D_\mathrm{shaft}\f$ Shaft damping factor
      };

      /// Buses for the WT3T drive-train model.
      enum class Wt3tBuses : size_t
      {
      };

      /// Signal inputs for the WT3T drive-train model.
      enum class Wt3tSignalInputs : size_t
      {
        pelec, ///< Required electrical power signal ID
        theta, ///< Optional blade pitch angle signal ID
        pm0,   ///< Optional mechanical power at the initial pitch signal ID
      };

      /// Signal outputs for the WT3T drive-train model.
      enum class Wt3tSignalOutputs : size_t
      {
        speedg, ///< Required generator speed output, absolute per unit signal ID
        speedt, ///< Optional turbine speed output, absolute per unit signal ID
      };

      /// Variables available through the monitor interface.
      enum class Wt3tMonitorableVariables : size_t
      {
        speedt, ///< Turbine speed (absolute)
        speedg, ///< Generator speed (absolute)
        twist,  ///< Shaft spring torque (component base)
        deltag, ///< Generator angle
        pmech,  ///< Mechanical power (system base)
      };

      /// Initial values for the WT3T drive-train model.
      enum class Wt3tInitialValues : size_t
      {
        speedg, ///< Generator speed output, absolute per unit
        speedt, ///< Turbine speed output, absolute per unit
        pelec,  ///< Electrical power
        theta,  ///< Blade pitch angle
        pm0,    ///< Mechanical power at the initial pitch
      };

      /**
       * @brief Model data for WT3T: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Wt3t
       */
      template <typename real_type, typename index_type>
      using Wt3tData =
          ComponentData<real_type,
                        index_type,
                        Wt3tParameters,
                        Wt3tBuses,
                        Wt3tSignalInputs,
                        Wt3tSignalOutputs,
                        Wt3tMonitorableVariables,
                        Wt3tInitialValues>;

      /// Type of the manifest of the WT3T data
      using Wt3tManifest = ComponentManifest<Wt3tParameters,
                                             Wt3tBuses,
                                             Wt3tSignalInputs,
                                             Wt3tSignalOutputs,
                                             Wt3tMonitorableVariables,
                                             Wt3tInitialValues>;

      /// Units, symbols and descriptions of the WT3T data
      inline constexpr Wt3tManifest WT3T_MANIFEST{
          .class_name     = "Wt3t",
          .description    = "Type 3 wind-turbine aerodynamic and drive-train model",
          .parameters     = {{
              {Wt3tParameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {Wt3tParameters::VW, "p.u.", "V_W", "Initial wind speed"},
              {Wt3tParameters::H, "s", "H", "Total inertia"},
              {Wt3tParameters::Damp, "p.u.", "D", "Damping factor of the one-mass model"},
              {Wt3tParameters::Kaero, "p.u./deg^2", "K_\\mathrm{aero}", "Aerodynamic gain factor"},
              {Wt3tParameters::Theta2, "deg", "\\theta_2", "Blade pitch at twice the rated wind speed"},
              {Wt3tParameters::Htfrac, "p.u.", "H_t^\\mathrm{frac}", "Turbine inertia fraction"},
              {Wt3tParameters::Freq1, "Hz", "F_1", "First shaft torsional resonant frequency"},
              {Wt3tParameters::DShaft, "p.u.", "D_\\mathrm{shaft}", "Shaft damping factor"},
          }},
          .buses          = {},
          .inputs         = {{
              {Wt3tSignalInputs::pelec, "Electrical power, system base"},
              {Wt3tSignalInputs::theta, "Blade pitch angle"},
              {Wt3tSignalInputs::pm0, "Mechanical power at the initial pitch, system base"},
          }},
          .outputs        = {{
              {Wt3tSignalOutputs::speedg, "Generator speed output, absolute per unit"},
              {Wt3tSignalOutputs::speedt, "Turbine speed output, absolute per unit"},
          }},
          .monitors       = {{
              {Wt3tMonitorableVariables::speedt, "p.u.", "Turbine speed, absolute"},
              {Wt3tMonitorableVariables::speedg, "p.u.", "Generator speed, absolute"},
              {Wt3tMonitorableVariables::twist, "p.u.", "Shaft spring torque, component base"},
              {Wt3tMonitorableVariables::deltag, "rad", "Generator angle"},
              {Wt3tMonitorableVariables::pmech, "p.u.", "Mechanical power, system base"},
          }},
          .initial_values = {{
              {Wt3tInitialValues::speedg, "p.u.", "Generator speed output, absolute per unit"},
              {Wt3tInitialValues::speedt, "p.u.", "Turbine speed output, absolute per unit"},
              {Wt3tInitialValues::pelec, "p.u.", "Electrical power"},
              {Wt3tInitialValues::theta, "deg", "Blade pitch angle"},
              {Wt3tInitialValues::pm0, "p.u.", "Mechanical power at the initial pitch"},
          }},
      };

      static_assert(WT3T_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
