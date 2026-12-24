/**
 * @file GastwdairData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the GASTWDAIR governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the GASTWDAIR governor model.
      enum class GastwdairParameters : size_t
      {
        Kdroop,     ///< \f$K_\mathrm{droop}\f$ Electrical power droop
        Kp,         ///< \f$K_P\f$ Proportional gain
        Ki,         ///< \f$K_I\f$ Integral gain
        Kd,         ///< \f$K_D\f$ Derivative gain
        Etd,        ///< \f$E_\mathrm{TD}\f$ Turbine and exhaust transport delay
        Tcd,        ///< \f$T_\mathrm{CD}\f$ Turbine discharge time constant
        Trate,      ///< \f$T^\mathrm{rate}\f$ Turbine-rating power base
        T,          ///< \f$T\f$ Fuel control transport delay
        MaxLimit,   ///< \f$V^{\max}\f$ Maximum fuel demand
        MinLimit,   ///< \f$V^{\min}\f$ Minimum fuel demand
        Ecr,        ///< \f$E_\mathrm{CR}\f$ Combustor transport delay
        K3,         ///< \f$K_3\f$ Fuel demand gain
        A,          ///< \f$A\f$ Valve positioner gain
        B,          ///< \f$B\f$ Valve positioner time constant
        C,          ///< \f$C\f$ Valve positioner constant
        TauF,       ///< \f$\tau_F\f$ Fuel system time constant
        Kf,         ///< \f$K_F\f$ Fuel system feedback gain
        K5,         ///< \f$K_5\f$ Lagged radiation-shield gain
        K4,         ///< \f$K_4\f$ Direct radiation-shield gain
        T3,         ///< \f$T_3\f$ Radiation-shield time constant
        T4,         ///< \f$T_4\f$ Thermocouple time constant
        TauT,       ///< \f$\tau_T\f$ Temperature control integration constant
        T5,         ///< \f$T_5\f$ Temperature control time constant
        Af1,        ///< \f$A_{f1}\f$ Exhaust temperature change per unit fuel flow
        Bf1,        ///< \f$B_{f1}\f$ Exhaust temperature change per unit speed
        Af2,        ///< \f$A_{f2}\f$ Turbine torque at zero fuel flow
        Bf2,        ///< \f$B_{f2}\f$ Turbine torque change per unit fuel flow
        Cf2,        ///< \f$C_{f2}\f$ Turbine torque change per unit speed
        Tr,         ///< \f$T_R\f$ Rated exhaust temperature
        K6,         ///< \f$K_6\f$ Minimum fuel flow
        Tc,         ///< \f$T_C\f$ Temperature control setpoint
        Td,         ///< \f$T_D\f$ Power transducer time constant
        Cf1,        ///< \f$C_{f1}\f$ Exhaust temperature change per degree of air temperature
        AirTemp,    ///< \f$T_\mathrm{air}\f$ Ambient air temperature
        AirTempNom, ///< \f$T_\mathrm{air}^\mathrm{nom}\f$ Nominal ambient air temperature
      };

      /// Buses for the GASTWDAIR governor model.
      enum class GastwdairBuses : size_t
      {
      };

      /// Signal inputs for the GASTWDAIR governor model.
      enum class GastwdairSignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        pelec, ///< Optional machine electrical power signal ID
        wref,  ///< Optional speed reference, deviation from synchronous speed signal ID
      };

      /// Signal outputs for the GASTWDAIR governor model.
      enum class GastwdairSignalOutputs : size_t
      {
        pmech, ///< Required mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class GastwdairMonitorableVariables : size_t
      {
        pmech,       ///< Mechanical power output (system base)
        fueldemand,  ///< Selected fuel demand (component base)
        fuel,        ///< Fuel flow (component base)
        temperature, ///< Measured exhaust temperature
      };

      /// Initial values for the GASTWDAIR governor model.
      enum class GastwdairInitialValues : size_t
      {
        pmech, ///< Mechanical power output
        speed, ///< Machine speed deviation
        pelec, ///< Machine electrical power
        wref,  ///< Speed reference, deviation from synchronous speed
      };

      /**
       * @brief Model data for GASTWDAIR: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Gastwdair
       */
      template <typename real_type, typename index_type>
      using GastwdairData =
          ComponentData<real_type,
                        index_type,
                        GastwdairParameters,
                        GastwdairBuses,
                        GastwdairSignalInputs,
                        GastwdairSignalOutputs,
                        GastwdairMonitorableVariables,
                        GastwdairInitialValues>;

      /// Type of the manifest of the GASTWDAIR data
      using GastwdairManifest = ComponentManifest<GastwdairParameters,
                                                  GastwdairBuses,
                                                  GastwdairSignalInputs,
                                                  GastwdairSignalOutputs,
                                                  GastwdairMonitorableVariables,
                                                  GastwdairInitialValues>;

      /// Units, symbols and descriptions of the GASTWDAIR data
      inline constexpr GastwdairManifest GASTWDAIR_MANIFEST{
          .class_name     = "Gastwdair",
          .description    = "Woodward gas turbine-governor model with a PID and an exhaust-temperature control corrected for air temperature",
          .parameters     = {{
              {GastwdairParameters::Kdroop, "p.u.", "K_\\mathrm{droop}", "Electrical power droop"},
              {GastwdairParameters::Kp, "p.u.", "K_P", "Proportional gain"},
              {GastwdairParameters::Ki, "p.u./s", "K_I", "Integral gain"},
              {GastwdairParameters::Kd, "s", "K_D", "Derivative gain"},
              {GastwdairParameters::Etd, "s", "E_\\mathrm{TD}", "Turbine and exhaust transport delay"},
              {GastwdairParameters::Tcd, "s", "T_\\mathrm{CD}", "Turbine discharge time constant"},
              {GastwdairParameters::Trate, "MW", "T^\\mathrm{rate}", "Turbine-rating power base"},
              {GastwdairParameters::T, "s", "T", "Fuel control transport delay"},
              {GastwdairParameters::MaxLimit, "p.u.", "V^{\\max}", "Maximum fuel demand"},
              {GastwdairParameters::MinLimit, "p.u.", "V^{\\min}", "Minimum fuel demand"},
              {GastwdairParameters::Ecr, "s", "E_\\mathrm{CR}", "Combustor transport delay"},
              {GastwdairParameters::K3, "p.u.", "K_3", "Fuel demand gain"},
              {GastwdairParameters::A, "p.u.", "A", "Valve positioner gain"},
              {GastwdairParameters::B, "s", "B", "Valve positioner time constant"},
              {GastwdairParameters::C, "p.u.", "C", "Valve positioner constant"},
              {GastwdairParameters::TauF, "s", "\\tau_F", "Fuel system time constant"},
              {GastwdairParameters::Kf, "p.u.", "K_F", "Fuel system feedback gain"},
              {GastwdairParameters::K5, "p.u.", "K_5", "Lagged radiation-shield gain"},
              {GastwdairParameters::K4, "p.u.", "K_4", "Direct radiation-shield gain"},
              {GastwdairParameters::T3, "s", "T_3", "Radiation-shield time constant"},
              {GastwdairParameters::T4, "s", "T_4", "Thermocouple time constant"},
              {GastwdairParameters::TauT, "deg s", "\\tau_T", "Temperature control integration constant"},
              {GastwdairParameters::T5, "s", "T_5", "Temperature control time constant"},
              {GastwdairParameters::Af1, "deg", "A_{f1}", "Exhaust temperature change per unit fuel flow"},
              {GastwdairParameters::Bf1, "deg", "B_{f1}", "Exhaust temperature change per unit speed"},
              {GastwdairParameters::Af2, "p.u.", "A_{f2}", "Turbine torque at zero fuel flow"},
              {GastwdairParameters::Bf2, "p.u.", "B_{f2}", "Turbine torque change per unit fuel flow"},
              {GastwdairParameters::Cf2, "p.u.", "C_{f2}", "Turbine torque change per unit speed"},
              {GastwdairParameters::Tr, "deg", "T_R", "Rated exhaust temperature"},
              {GastwdairParameters::K6, "p.u.", "K_6", "Minimum fuel flow"},
              {GastwdairParameters::Tc, "deg", "T_C", "Temperature control setpoint"},
              {GastwdairParameters::Td, "s", "T_D", "Power transducer time constant"},
              {GastwdairParameters::Cf1, "-", "C_{f1}", "Exhaust temperature change per degree of air temperature"},
              {GastwdairParameters::AirTemp, "deg", "T_\\mathrm{air}", "Ambient air temperature"},
              {GastwdairParameters::AirTempNom, "deg", "T_\\mathrm{air}^\\mathrm{nom}", "Nominal ambient air temperature"},
          }},
          .buses          = {},
          .inputs         = {{
              {GastwdairSignalInputs::speed, "Machine speed deviation"},
              {GastwdairSignalInputs::pelec, "Machine electrical power, system base"},
              {GastwdairSignalInputs::wref, "Speed reference, deviation from synchronous speed"},
          }},
          .outputs        = {{
              {GastwdairSignalOutputs::pmech, "Mechanical power output"},
          }},
          .monitors       = {{
              {GastwdairMonitorableVariables::pmech, "p.u.", "Mechanical power output, system base"},
              {GastwdairMonitorableVariables::fueldemand, "p.u.", "Selected fuel demand, component base"},
              {GastwdairMonitorableVariables::fuel, "p.u.", "Fuel flow, component base"},
              {GastwdairMonitorableVariables::temperature, "deg", "Measured exhaust temperature"},
          }},
          .initial_values = {{
              {GastwdairInitialValues::pmech, "p.u.", "Mechanical power output"},
              {GastwdairInitialValues::speed, "p.u.", "Machine speed deviation"},
              {GastwdairInitialValues::pelec, "p.u.", "Machine electrical power"},
              {GastwdairInitialValues::wref, "p.u.", "Speed reference, deviation from synchronous speed"},
          }},
      };

      static_assert(GASTWDAIR_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
