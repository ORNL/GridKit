/**
 * @file Bbgov1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the BBGOV1 governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the BBGOV1 governor model.
      enum class Bbgov1Parameters : size_t
      {
        mva,    ///< \f$S^\mathrm{base}\f$ Component power base
        fcut,   ///< \f$f_\mathrm{cut}\f$ Speed deadband half-width
        Ks,     ///< \f$K_S\f$ Speed gain, reciprocal of droop
        Kls,    ///< \f$K_\mathrm{LS}\f$ Setpoint rate limiter gain
        Kg,     ///< \f$K_G\f$ Setpoint integrator gain
        Kp,     ///< \f$K_P\f$ Power controller gain
        Tn,     ///< \f$T_N\f$ Power controller integral time constant
        Kd,     ///< \f$K_D\f$ Valve demand gain
        Td,     ///< \f$T_D\f$ Valve demand time constant
        T4,     ///< \f$T_4\f$ Turbine inlet time constant
        K2,     ///< \f$K_2\f$ Reheated power fraction
        T5,     ///< \f$T_5\f$ Reheater time constant
        K3,     ///< \f$K_3\f$ Second stage power fraction
        T6,     ///< \f$T_6\f$ Second stage time constant
        T1,     ///< \f$T_1\f$ Power feedback time constant
        Switch, ///< \f$S_W\f$ Power feedback selector
        Pmax,   ///< \f$P^{\max}\f$ Maximum valve demand
        Pmin,   ///< \f$P^{\min}\f$ Minimum valve demand
      };

      /// Buses for the BBGOV1 governor model.
      enum class Bbgov1Buses : size_t
      {
      };

      /// Signal inputs for the BBGOV1 governor model.
      enum class Bbgov1SignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        pelec, ///< Optional machine electrical power signal ID
        pref,  ///< Optional active-power reference signal ID
        paux,  ///< Optional auxiliary power input signal ID
      };

      /// Signal outputs for the BBGOV1 governor model.
      enum class Bbgov1SignalOutputs : size_t
      {
        pmech, ///< Required mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Bbgov1MonitorableVariables : size_t
      {
        pmech,    ///< Mechanical power output (system base)
        setpoint, ///< Setpoint integrator (component base)
        valve,    ///< Valve demand (component base)
        pmeas,    ///< Filtered power feedback (component base)
      };

      /// Initial values for the BBGOV1 governor model.
      enum class Bbgov1InitialValues : size_t
      {
        pmech, ///< Mechanical power output
        speed, ///< Machine speed deviation
        pelec, ///< Machine electrical power
        paux,  ///< Auxiliary power input
        pref,  ///< Active-power reference
      };

      /**
       * @brief Model data for BBGOV1: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Bbgov1
       */
      template <typename real_type, typename index_type>
      using Bbgov1Data =
          ComponentData<real_type,
                        index_type,
                        Bbgov1Parameters,
                        Bbgov1Buses,
                        Bbgov1SignalInputs,
                        Bbgov1SignalOutputs,
                        Bbgov1MonitorableVariables,
                        Bbgov1InitialValues>;

      /// Type of the manifest of the BBGOV1 data
      using Bbgov1Manifest = ComponentManifest<Bbgov1Parameters,
                                               Bbgov1Buses,
                                               Bbgov1SignalInputs,
                                               Bbgov1SignalOutputs,
                                               Bbgov1MonitorableVariables,
                                               Bbgov1InitialValues>;

      /// Units, symbols and descriptions of the BBGOV1 data
      inline constexpr Bbgov1Manifest BBGOV1_MANIFEST{
          .class_name     = "Bbgov1",
          .description    = "European steam turbine-governor model with a rate-limited setpoint and a power controller",
          .parameters     = {{
              {Bbgov1Parameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {Bbgov1Parameters::fcut, "p.u.", "f_\\mathrm{cut}", "Speed deadband half-width"},
              {Bbgov1Parameters::Ks, "p.u.", "K_S", "Speed gain, reciprocal of droop"},
              {Bbgov1Parameters::Kls, "p.u.", "K_\\mathrm{LS}", "Setpoint rate limiter gain"},
              {Bbgov1Parameters::Kg, "p.u./s", "K_G", "Setpoint integrator gain"},
              {Bbgov1Parameters::Kp, "p.u.", "K_P", "Power controller gain"},
              {Bbgov1Parameters::Tn, "s", "T_N", "Power controller integral time constant"},
              {Bbgov1Parameters::Kd, "p.u.", "K_D", "Valve demand gain"},
              {Bbgov1Parameters::Td, "s", "T_D", "Valve demand time constant"},
              {Bbgov1Parameters::T4, "s", "T_4", "Turbine inlet time constant"},
              {Bbgov1Parameters::K2, "p.u.", "K_2", "Reheated power fraction"},
              {Bbgov1Parameters::T5, "s", "T_5", "Reheater time constant"},
              {Bbgov1Parameters::K3, "p.u.", "K_3", "Second stage power fraction"},
              {Bbgov1Parameters::T6, "s", "T_6", "Second stage time constant"},
              {Bbgov1Parameters::T1, "s", "T_1", "Power feedback time constant"},
              {Bbgov1Parameters::Switch, "integer", "S_W", "Power feedback selector"},
              {Bbgov1Parameters::Pmax, "p.u.", "P^{\\max}", "Maximum valve demand"},
              {Bbgov1Parameters::Pmin, "p.u.", "P^{\\min}", "Minimum valve demand"},
          }},
          .buses          = {},
          .inputs         = {{
              {Bbgov1SignalInputs::speed, "Machine speed deviation"},
              {Bbgov1SignalInputs::pelec, "Machine electrical power, system base"},
              {Bbgov1SignalInputs::pref, "Active-power reference, system base"},
              {Bbgov1SignalInputs::paux, "Auxiliary power input, system base"},
          }},
          .outputs        = {{
              {Bbgov1SignalOutputs::pmech, "Mechanical power output"},
          }},
          .monitors       = {{
              {Bbgov1MonitorableVariables::pmech, "p.u.", "Mechanical power output, system base"},
              {Bbgov1MonitorableVariables::setpoint, "p.u.", "Setpoint integrator, component base"},
              {Bbgov1MonitorableVariables::valve, "p.u.", "Valve demand, component base"},
              {Bbgov1MonitorableVariables::pmeas, "p.u.", "Filtered power feedback, component base"},
          }},
          .initial_values = {{
              {Bbgov1InitialValues::pmech, "p.u.", "Mechanical power output"},
              {Bbgov1InitialValues::speed, "p.u.", "Machine speed deviation"},
              {Bbgov1InitialValues::pelec, "p.u.", "Machine electrical power"},
              {Bbgov1InitialValues::paux, "p.u.", "Auxiliary power input"},
              {Bbgov1InitialValues::pref, "p.u.", "Active-power reference"},
          }},
      };

      static_assert(BBGOV1_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
