/**
 * @file GastwdData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the GASTWD governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the GASTWD governor model.
      enum class GastwdParameters : size_t
      {
        Kdroop,   ///< \f$K_\mathrm{droop}\f$ Electrical power droop
        Kp,       ///< \f$K_P\f$ Proportional gain
        Ki,       ///< \f$K_I\f$ Integral gain
        Kd,       ///< \f$K_D\f$ Derivative gain
        Etd,      ///< \f$E_\mathrm{TD}\f$ Turbine and exhaust transport delay
        Tcd,      ///< \f$T_\mathrm{CD}\f$ Turbine discharge time constant
        Trate,    ///< \f$T^\mathrm{rate}\f$ Turbine-rating power base
        T,        ///< \f$T\f$ Fuel control transport delay
        MaxLimit, ///< \f$V^{\max}\f$ Maximum fuel demand
        MinLimit, ///< \f$V^{\min}\f$ Minimum fuel demand
        Ecr,      ///< \f$E_\mathrm{CR}\f$ Combustor transport delay
        K3,       ///< \f$K_3\f$ Fuel demand gain
        A,        ///< \f$A\f$ Valve positioner gain
        B,        ///< \f$B\f$ Valve positioner time constant
        C,        ///< \f$C\f$ Valve positioner constant
        TauF,     ///< \f$\tau_F\f$ Fuel system time constant
        Kf,       ///< \f$K_F\f$ Fuel system feedback gain
        K5,       ///< \f$K_5\f$ Lagged radiation-shield gain
        K4,       ///< \f$K_4\f$ Direct radiation-shield gain
        T3,       ///< \f$T_3\f$ Radiation-shield time constant
        T4,       ///< \f$T_4\f$ Thermocouple time constant
        TauT,     ///< \f$\tau_T\f$ Temperature control integration constant
        T5,       ///< \f$T_5\f$ Temperature control time constant
        Af1,      ///< \f$A_{f1}\f$ Exhaust temperature change per unit fuel flow
        Bf1,      ///< \f$B_{f1}\f$ Exhaust temperature change per unit speed
        Af2,      ///< \f$A_{f2}\f$ Turbine torque at zero fuel flow
        Bf2,      ///< \f$B_{f2}\f$ Turbine torque change per unit fuel flow
        Cf2,      ///< \f$C_{f2}\f$ Turbine torque change per unit speed
        Tr,       ///< \f$T_R\f$ Rated exhaust temperature
        K6,       ///< \f$K_6\f$ Minimum fuel flow
        Tc,       ///< \f$T_C\f$ Temperature control setpoint
        Td,       ///< \f$T_D\f$ Power transducer time constant
        dbH,      ///< \f$D_H\f$ Upper speed deadband
        dbL,      ///< \f$D_L\f$ Lower speed deadband
      };

      /// Buses for the GASTWD governor model.
      enum class GastwdBuses : size_t
      {
      };

      /// Signal inputs for the GASTWD governor model.
      enum class GastwdSignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        pelec, ///< Optional machine electrical power signal ID
        wref,  ///< Optional speed reference, deviation from synchronous speed signal ID
      };

      /// Signal outputs for the GASTWD governor model.
      enum class GastwdSignalOutputs : size_t
      {
        pmech, ///< Required mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class GastwdMonitorableVariables : size_t
      {
        pmech,       ///< Mechanical power output (system base)
        fueldemand,  ///< Selected fuel demand (component base)
        fuel,        ///< Fuel flow (component base)
        temperature, ///< Measured exhaust temperature
      };

      /// Initial values for the GASTWD governor model.
      enum class GastwdInitialValues : size_t
      {
        pmech, ///< Mechanical power output
        speed, ///< Machine speed deviation
        pelec, ///< Machine electrical power
        wref,  ///< Speed reference, deviation from synchronous speed
      };

      /**
       * @brief Model data for GASTWD: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Gastwd
       */
      template <typename real_type, typename index_type>
      using GastwdData =
          ComponentData<real_type,
                        index_type,
                        GastwdParameters,
                        GastwdBuses,
                        GastwdSignalInputs,
                        GastwdSignalOutputs,
                        GastwdMonitorableVariables,
                        GastwdInitialValues>;

      /// Type of the manifest of the GASTWD data
      using GastwdManifest = ComponentManifest<GastwdParameters,
                                               GastwdBuses,
                                               GastwdSignalInputs,
                                               GastwdSignalOutputs,
                                               GastwdMonitorableVariables,
                                               GastwdInitialValues>;

      /// Units, symbols and descriptions of the GASTWD data
      inline constexpr GastwdManifest GASTWD_MANIFEST{
          .class_name     = "Gastwd",
          .description    = "Woodward gas turbine-governor model with a PID and an exhaust-temperature control",
          .parameters     = {{
              {GastwdParameters::Kdroop, "p.u.", "K_\\mathrm{droop}", "Electrical power droop"},
              {GastwdParameters::Kp, "p.u.", "K_P", "Proportional gain"},
              {GastwdParameters::Ki, "p.u./s", "K_I", "Integral gain"},
              {GastwdParameters::Kd, "s", "K_D", "Derivative gain"},
              {GastwdParameters::Etd, "s", "E_\\mathrm{TD}", "Turbine and exhaust transport delay"},
              {GastwdParameters::Tcd, "s", "T_\\mathrm{CD}", "Turbine discharge time constant"},
              {GastwdParameters::Trate, "MW", "T^\\mathrm{rate}", "Turbine-rating power base"},
              {GastwdParameters::T, "s", "T", "Fuel control transport delay"},
              {GastwdParameters::MaxLimit, "p.u.", "V^{\\max}", "Maximum fuel demand"},
              {GastwdParameters::MinLimit, "p.u.", "V^{\\min}", "Minimum fuel demand"},
              {GastwdParameters::Ecr, "s", "E_\\mathrm{CR}", "Combustor transport delay"},
              {GastwdParameters::K3, "p.u.", "K_3", "Fuel demand gain"},
              {GastwdParameters::A, "p.u.", "A", "Valve positioner gain"},
              {GastwdParameters::B, "s", "B", "Valve positioner time constant"},
              {GastwdParameters::C, "p.u.", "C", "Valve positioner constant"},
              {GastwdParameters::TauF, "s", "\\tau_F", "Fuel system time constant"},
              {GastwdParameters::Kf, "p.u.", "K_F", "Fuel system feedback gain"},
              {GastwdParameters::K5, "p.u.", "K_5", "Lagged radiation-shield gain"},
              {GastwdParameters::K4, "p.u.", "K_4", "Direct radiation-shield gain"},
              {GastwdParameters::T3, "s", "T_3", "Radiation-shield time constant"},
              {GastwdParameters::T4, "s", "T_4", "Thermocouple time constant"},
              {GastwdParameters::TauT, "deg s", "\\tau_T", "Temperature control integration constant"},
              {GastwdParameters::T5, "s", "T_5", "Temperature control time constant"},
              {GastwdParameters::Af1, "deg", "A_{f1}", "Exhaust temperature change per unit fuel flow"},
              {GastwdParameters::Bf1, "deg", "B_{f1}", "Exhaust temperature change per unit speed"},
              {GastwdParameters::Af2, "p.u.", "A_{f2}", "Turbine torque at zero fuel flow"},
              {GastwdParameters::Bf2, "p.u.", "B_{f2}", "Turbine torque change per unit fuel flow"},
              {GastwdParameters::Cf2, "p.u.", "C_{f2}", "Turbine torque change per unit speed"},
              {GastwdParameters::Tr, "deg", "T_R", "Rated exhaust temperature"},
              {GastwdParameters::K6, "p.u.", "K_6", "Minimum fuel flow"},
              {GastwdParameters::Tc, "deg", "T_C", "Temperature control setpoint"},
              {GastwdParameters::Td, "s", "T_D", "Power transducer time constant"},
              {GastwdParameters::dbH, "p.u.", "D_H", "Upper speed deadband"},
              {GastwdParameters::dbL, "p.u.", "D_L", "Lower speed deadband"},
          }},
          .buses          = {},
          .inputs         = {{
              {GastwdSignalInputs::speed, "Machine speed deviation"},
              {GastwdSignalInputs::pelec, "Machine electrical power, system base"},
              {GastwdSignalInputs::wref, "Speed reference, deviation from synchronous speed"},
          }},
          .outputs        = {{
              {GastwdSignalOutputs::pmech, "Mechanical power output"},
          }},
          .monitors       = {{
              {GastwdMonitorableVariables::pmech, "p.u.", "Mechanical power output, system base"},
              {GastwdMonitorableVariables::fueldemand, "p.u.", "Selected fuel demand, component base"},
              {GastwdMonitorableVariables::fuel, "p.u.", "Fuel flow, component base"},
              {GastwdMonitorableVariables::temperature, "deg", "Measured exhaust temperature"},
          }},
          .initial_values = {{
              {GastwdInitialValues::pmech, "p.u.", "Mechanical power output"},
              {GastwdInitialValues::speed, "p.u.", "Machine speed deviation"},
              {GastwdInitialValues::pelec, "p.u.", "Machine electrical power"},
              {GastwdInitialValues::wref, "p.u.", "Speed reference, deviation from synchronous speed"},
          }},
      };

      static_assert(GASTWD_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
