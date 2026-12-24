/**
 * @file Degov1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the DEGOV1 governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the DEGOV1 governor model.
      enum class Degov1Parameters : size_t
      {
        Trate,        ///< \f$T^\mathrm{rate}\f$ Turbine-rating power base
        DroopControl, ///< \f$s_D\f$ Droop feedback selector
        T1,           ///< \f$T_1\f$ First control-box time constant
        T2,           ///< \f$T_2\f$ Second control-box time constant
        T3,           ///< \f$T_3\f$ Control-box lead time constant
        K,            ///< \f$K\f$ Actuator gain
        T4,           ///< \f$T_4\f$ Actuator lead time constant
        T5,           ///< \f$T_5\f$ Actuator lag time constant
        T6,           ///< \f$T_6\f$ Actuator servo time constant
        Td,           ///< \f$T_D\f$ Engine transport delay
        Tmax,         ///< \f$T^{\max}\f$ Maximum engine torque
        Tmin,         ///< \f$T^{\min}\f$ Minimum engine torque
        Droop,        ///< \f$R\f$ Steady-state droop
        Te,           ///< \f$T_E\f$ Power transducer time constant
        dbH,          ///< \f$D_H\f$ Upper speed deadband
        dbL,          ///< \f$D_L\f$ Lower speed deadband
      };

      /// Buses for the DEGOV1 governor model.
      enum class Degov1Buses : size_t
      {
      };

      /// Signal inputs for the DEGOV1 governor model.
      enum class Degov1SignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        pelec, ///< Optional machine electrical power signal ID
        pref,  ///< Optional active-power reference signal ID
        paux,  ///< Optional auxiliary power input signal ID
      };

      /// Signal outputs for the DEGOV1 governor model.
      enum class Degov1SignalOutputs : size_t
      {
        pmech, ///< Required mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Degov1MonitorableVariables : size_t
      {
        pmech,  ///< Mechanical power output (system base)
        torque, ///< Engine torque (component base)
      };

      /// Initial values for the DEGOV1 governor model.
      enum class Degov1InitialValues : size_t
      {
        pmech, ///< Mechanical power output
        speed, ///< Machine speed deviation
        pelec, ///< Machine electrical power
        paux,  ///< Auxiliary power input
        pref,  ///< Active-power reference
      };

      /**
       * @brief Model data for DEGOV1: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Degov1
       */
      template <typename real_type, typename index_type>
      using Degov1Data =
          ComponentData<real_type,
                        index_type,
                        Degov1Parameters,
                        Degov1Buses,
                        Degov1SignalInputs,
                        Degov1SignalOutputs,
                        Degov1MonitorableVariables,
                        Degov1InitialValues>;

      /// Type of the manifest of the DEGOV1 data
      using Degov1Manifest = ComponentManifest<Degov1Parameters,
                                               Degov1Buses,
                                               Degov1SignalInputs,
                                               Degov1SignalOutputs,
                                               Degov1MonitorableVariables,
                                               Degov1InitialValues>;

      /// Units, symbols and descriptions of the DEGOV1 data
      inline constexpr Degov1Manifest DEGOV1_MANIFEST{
          .class_name     = "Degov1",
          .description    = "Woodward diesel governor model with a throttle or power droop",
          .parameters     = {{
              {Degov1Parameters::Trate, "MW", "T^\\mathrm{rate}", "Turbine-rating power base"},
              {Degov1Parameters::DroopControl, "integer", "s_D", "Droop feedback selector"},
              {Degov1Parameters::T1, "s", "T_1", "First control-box time constant"},
              {Degov1Parameters::T2, "s", "T_2", "Second control-box time constant"},
              {Degov1Parameters::T3, "s", "T_3", "Control-box lead time constant"},
              {Degov1Parameters::K, "p.u./s", "K", "Actuator gain"},
              {Degov1Parameters::T4, "s", "T_4", "Actuator lead time constant"},
              {Degov1Parameters::T5, "s", "T_5", "Actuator lag time constant"},
              {Degov1Parameters::T6, "s", "T_6", "Actuator servo time constant"},
              {Degov1Parameters::Td, "s", "T_D", "Engine transport delay"},
              {Degov1Parameters::Tmax, "p.u.", "T^{\\max}", "Maximum engine torque"},
              {Degov1Parameters::Tmin, "p.u.", "T^{\\min}", "Minimum engine torque"},
              {Degov1Parameters::Droop, "p.u.", "R", "Steady-state droop"},
              {Degov1Parameters::Te, "s", "T_E", "Power transducer time constant"},
              {Degov1Parameters::dbH, "p.u.", "D_H", "Upper speed deadband"},
              {Degov1Parameters::dbL, "p.u.", "D_L", "Lower speed deadband"},
          }},
          .buses          = {},
          .inputs         = {{
              {Degov1SignalInputs::speed, "Machine speed deviation"},
              {Degov1SignalInputs::pelec, "Machine electrical power, system base"},
              {Degov1SignalInputs::pref, "Active-power reference, system base"},
              {Degov1SignalInputs::paux, "Auxiliary power input, system base"},
          }},
          .outputs        = {{
              {Degov1SignalOutputs::pmech, "Mechanical power output"},
          }},
          .monitors       = {{
              {Degov1MonitorableVariables::pmech, "p.u.", "Mechanical power output, system base"},
              {Degov1MonitorableVariables::torque, "p.u.", "Engine torque, component base"},
          }},
          .initial_values = {{
              {Degov1InitialValues::pmech, "p.u.", "Mechanical power output"},
              {Degov1InitialValues::speed, "p.u.", "Machine speed deviation"},
              {Degov1InitialValues::pelec, "p.u.", "Machine electrical power"},
              {Degov1InitialValues::paux, "p.u.", "Auxiliary power input"},
              {Degov1InitialValues::pref, "p.u.", "Active-power reference"},
          }},
      };

      static_assert(DEGOV1_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
