/**
 * @file Wt3t1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the WT3T1 drive-train model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the WT3T1 drive-train model.
      enum class Wt3t1Parameters : size_t
      {
        mva,    ///< \f$S^\mathrm{base}\f$ Component power base
        VW,     ///< \f$V_W\f$ Initial wind speed
        H,      ///< \f$H\f$ Total inertia
        Damp,   ///< \f$D\f$ Damping factor
        Kaero,  ///< \f$K_\mathrm{aero}\f$ Aerodynamic gain factor
        Theta2, ///< \f$\theta_2\f$ Blade pitch at twice the rated wind speed
        Htfrac, ///< \f$H_t^\mathrm{frac}\f$ Turbine inertia fraction
        Freq1,  ///< \f$F_1\f$ First shaft torsional resonant frequency
        DShaft, ///< \f$D_\mathrm{shaft}\f$ Shaft damping factor
      };

      /// Buses for the WT3T1 drive-train model.
      enum class Wt3t1Buses : size_t
      {
      };

      /// Signal inputs for the WT3T1 drive-train model.
      enum class Wt3t1SignalInputs : size_t
      {
        pelec, ///< Required electrical power signal ID
        theta, ///< Optional blade pitch angle signal ID
        pm0,   ///< Optional mechanical power at the initial pitch signal ID
      };

      /// Signal outputs for the WT3T1 drive-train model.
      enum class Wt3t1SignalOutputs : size_t
      {
        speedg, ///< Required generator speed output, absolute per unit signal ID
        speedt, ///< Optional turbine speed output, absolute per unit signal ID
      };

      /// Variables available through the monitor interface.
      enum class Wt3t1MonitorableVariables : size_t
      {
        speedt, ///< Turbine speed (absolute)
        speedg, ///< Generator speed (absolute)
        twist,  ///< Shaft spring torque (component base)
        deltag, ///< Generator angle
        pmech,  ///< Mechanical power (system base)
      };

      /// Initial values for the WT3T1 drive-train model.
      enum class Wt3t1InitialValues : size_t
      {
        speedg, ///< Generator speed output, absolute per unit
        speedt, ///< Turbine speed output, absolute per unit
        pelec,  ///< Electrical power
        theta,  ///< Blade pitch angle
        pm0,    ///< Mechanical power at the initial pitch
      };

      /**
       * @brief Model data for WT3T1: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Wt3t1
       */
      template <typename real_type, typename index_type>
      using Wt3t1Data =
          ComponentData<real_type,
                        index_type,
                        Wt3t1Parameters,
                        Wt3t1Buses,
                        Wt3t1SignalInputs,
                        Wt3t1SignalOutputs,
                        Wt3t1MonitorableVariables,
                        Wt3t1InitialValues>;

      /// Type of the manifest of the WT3T1 data
      using Wt3t1Manifest = ComponentManifest<Wt3t1Parameters,
                                              Wt3t1Buses,
                                              Wt3t1SignalInputs,
                                              Wt3t1SignalOutputs,
                                              Wt3t1MonitorableVariables,
                                              Wt3t1InitialValues>;

      /// Units, symbols and descriptions of the WT3T1 data
      inline constexpr Wt3t1Manifest WT3T1_MANIFEST{
          .class_name     = "Wt3t1",
          .description    = "Type 3 wind-turbine aerodynamic and two-mass drive-train model",
          .parameters     = {{
              {Wt3t1Parameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {Wt3t1Parameters::VW, "p.u.", "V_W", "Initial wind speed"},
              {Wt3t1Parameters::H, "s", "H", "Total inertia"},
              {Wt3t1Parameters::Damp, "p.u.", "D", "Damping factor"},
              {Wt3t1Parameters::Kaero, "p.u./deg^2", "K_\\mathrm{aero}", "Aerodynamic gain factor"},
              {Wt3t1Parameters::Theta2, "deg", "\\theta_2", "Blade pitch at twice the rated wind speed"},
              {Wt3t1Parameters::Htfrac, "p.u.", "H_t^\\mathrm{frac}", "Turbine inertia fraction"},
              {Wt3t1Parameters::Freq1, "Hz", "F_1", "First shaft torsional resonant frequency"},
              {Wt3t1Parameters::DShaft, "p.u.", "D_\\mathrm{shaft}", "Shaft damping factor"},
          }},
          .buses          = {},
          .inputs         = {{
              {Wt3t1SignalInputs::pelec, "Electrical power, system base"},
              {Wt3t1SignalInputs::theta, "Blade pitch angle"},
              {Wt3t1SignalInputs::pm0, "Mechanical power at the initial pitch, system base"},
          }},
          .outputs        = {{
              {Wt3t1SignalOutputs::speedg, "Generator speed output, absolute per unit"},
              {Wt3t1SignalOutputs::speedt, "Turbine speed output, absolute per unit"},
          }},
          .monitors       = {{
              {Wt3t1MonitorableVariables::speedt, "p.u.", "Turbine speed, absolute"},
              {Wt3t1MonitorableVariables::speedg, "p.u.", "Generator speed, absolute"},
              {Wt3t1MonitorableVariables::twist, "p.u.", "Shaft spring torque, component base"},
              {Wt3t1MonitorableVariables::deltag, "rad", "Generator angle"},
              {Wt3t1MonitorableVariables::pmech, "p.u.", "Mechanical power, system base"},
          }},
          .initial_values = {{
              {Wt3t1InitialValues::speedg, "p.u.", "Generator speed output, absolute per unit"},
              {Wt3t1InitialValues::speedt, "p.u.", "Turbine speed output, absolute per unit"},
              {Wt3t1InitialValues::pelec, "p.u.", "Electrical power"},
              {Wt3t1InitialValues::theta, "deg", "Blade pitch angle"},
              {Wt3t1InitialValues::pm0, "p.u.", "Mechanical power at the initial pitch"},
          }},
      };

      static_assert(WT3T1_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
