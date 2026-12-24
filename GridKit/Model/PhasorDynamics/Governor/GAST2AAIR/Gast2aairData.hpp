/**
 * @file Gast2aairData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the GAST2AAIR governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the GAST2AAIR governor model.
      enum class Gast2aairParameters : size_t
      {
        W,          ///< \f$W\f$ Governor gain
        X,          ///< \f$X\f$ Governor lead time constant
        Y,          ///< \f$Y\f$ Governor lag time constant
        Z,          ///< \f$Z\f$ Governor mode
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
        Cf1,        ///< \f$C_{f1}\f$ Exhaust temperature change per degree of air temperature
        AirTemp,    ///< \f$T_\mathrm{air}\f$ Ambient air temperature
        AirTempNom, ///< \f$T_\mathrm{air}^\mathrm{nom}\f$ Nominal ambient air temperature
      };

      /// Buses for the GAST2AAIR governor model.
      enum class Gast2aairBuses : size_t
      {
      };

      /// Signal inputs for the GAST2AAIR governor model.
      enum class Gast2aairSignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        pref,  ///< Optional active-power reference signal ID
        paux,  ///< Optional auxiliary power input signal ID
      };

      /// Signal outputs for the GAST2AAIR governor model.
      enum class Gast2aairSignalOutputs : size_t
      {
        pmech, ///< Required mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Gast2aairMonitorableVariables : size_t
      {
        pmech,       ///< Mechanical power output (system base)
        fueldemand,  ///< Selected fuel demand (component base)
        fuel,        ///< Fuel flow (component base)
        temperature, ///< Measured exhaust temperature
      };

      /// Initial values for the GAST2AAIR governor model.
      enum class Gast2aairInitialValues : size_t
      {
        pmech, ///< Mechanical power output
        speed, ///< Machine speed deviation
        paux,  ///< Auxiliary power input
        pref,  ///< Active-power reference
      };

      /**
       * @brief Model data for GAST2AAIR: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Gast2aair
       */
      template <typename real_type, typename index_type>
      using Gast2aairData =
          ComponentData<real_type,
                        index_type,
                        Gast2aairParameters,
                        Gast2aairBuses,
                        Gast2aairSignalInputs,
                        Gast2aairSignalOutputs,
                        Gast2aairMonitorableVariables,
                        Gast2aairInitialValues>;

      /// Type of the manifest of the GAST2AAIR data
      using Gast2aairManifest = ComponentManifest<Gast2aairParameters,
                                                  Gast2aairBuses,
                                                  Gast2aairSignalInputs,
                                                  Gast2aairSignalOutputs,
                                                  Gast2aairMonitorableVariables,
                                                  Gast2aairInitialValues>;

      /// Units, symbols and descriptions of the GAST2AAIR data
      inline constexpr Gast2aairManifest GAST2AAIR_MANIFEST{
          .class_name     = "Gast2aair",
          .description    = "Gas turbine-governor model with a speed governor and an exhaust-temperature control corrected for air temperature",
          .parameters     = {{
              {Gast2aairParameters::W, "p.u.", "W", "Governor gain"},
              {Gast2aairParameters::X, "s", "X", "Governor lead time constant"},
              {Gast2aairParameters::Y, "s", "Y", "Governor lag time constant"},
              {Gast2aairParameters::Z, "integer", "Z", "Governor mode"},
              {Gast2aairParameters::Etd, "s", "E_\\mathrm{TD}", "Turbine and exhaust transport delay"},
              {Gast2aairParameters::Tcd, "s", "T_\\mathrm{CD}", "Turbine discharge time constant"},
              {Gast2aairParameters::Trate, "MW", "T^\\mathrm{rate}", "Turbine-rating power base"},
              {Gast2aairParameters::T, "s", "T", "Fuel control transport delay"},
              {Gast2aairParameters::MaxLimit, "p.u.", "V^{\\max}", "Maximum fuel demand"},
              {Gast2aairParameters::MinLimit, "p.u.", "V^{\\min}", "Minimum fuel demand"},
              {Gast2aairParameters::Ecr, "s", "E_\\mathrm{CR}", "Combustor transport delay"},
              {Gast2aairParameters::K3, "p.u.", "K_3", "Fuel demand gain"},
              {Gast2aairParameters::A, "p.u.", "A", "Valve positioner gain"},
              {Gast2aairParameters::B, "s", "B", "Valve positioner time constant"},
              {Gast2aairParameters::C, "p.u.", "C", "Valve positioner constant"},
              {Gast2aairParameters::TauF, "s", "\\tau_F", "Fuel system time constant"},
              {Gast2aairParameters::Kf, "p.u.", "K_F", "Fuel system feedback gain"},
              {Gast2aairParameters::K5, "p.u.", "K_5", "Lagged radiation-shield gain"},
              {Gast2aairParameters::K4, "p.u.", "K_4", "Direct radiation-shield gain"},
              {Gast2aairParameters::T3, "s", "T_3", "Radiation-shield time constant"},
              {Gast2aairParameters::T4, "s", "T_4", "Thermocouple time constant"},
              {Gast2aairParameters::TauT, "deg s", "\\tau_T", "Temperature control integration constant"},
              {Gast2aairParameters::T5, "s", "T_5", "Temperature control time constant"},
              {Gast2aairParameters::Af1, "deg", "A_{f1}", "Exhaust temperature change per unit fuel flow"},
              {Gast2aairParameters::Bf1, "deg", "B_{f1}", "Exhaust temperature change per unit speed"},
              {Gast2aairParameters::Af2, "p.u.", "A_{f2}", "Turbine torque at zero fuel flow"},
              {Gast2aairParameters::Bf2, "p.u.", "B_{f2}", "Turbine torque change per unit fuel flow"},
              {Gast2aairParameters::Cf2, "p.u.", "C_{f2}", "Turbine torque change per unit speed"},
              {Gast2aairParameters::Tr, "deg", "T_R", "Rated exhaust temperature"},
              {Gast2aairParameters::K6, "p.u.", "K_6", "Minimum fuel flow"},
              {Gast2aairParameters::Tc, "deg", "T_C", "Temperature control setpoint"},
              {Gast2aairParameters::Cf1, "-", "C_{f1}", "Exhaust temperature change per degree of air temperature"},
              {Gast2aairParameters::AirTemp, "deg", "T_\\mathrm{air}", "Ambient air temperature"},
              {Gast2aairParameters::AirTempNom, "deg", "T_\\mathrm{air}^\\mathrm{nom}", "Nominal ambient air temperature"},
          }},
          .buses          = {},
          .inputs         = {{
              {Gast2aairSignalInputs::speed, "Machine speed deviation"},
              {Gast2aairSignalInputs::pref, "Active-power reference, system base"},
              {Gast2aairSignalInputs::paux, "Auxiliary power input, system base"},
          }},
          .outputs        = {{
              {Gast2aairSignalOutputs::pmech, "Mechanical power output"},
          }},
          .monitors       = {{
              {Gast2aairMonitorableVariables::pmech, "p.u.", "Mechanical power output, system base"},
              {Gast2aairMonitorableVariables::fueldemand, "p.u.", "Selected fuel demand, component base"},
              {Gast2aairMonitorableVariables::fuel, "p.u.", "Fuel flow, component base"},
              {Gast2aairMonitorableVariables::temperature, "deg", "Measured exhaust temperature"},
          }},
          .initial_values = {{
              {Gast2aairInitialValues::pmech, "p.u.", "Mechanical power output"},
              {Gast2aairInitialValues::speed, "p.u.", "Machine speed deviation"},
              {Gast2aairInitialValues::paux, "p.u.", "Auxiliary power input"},
              {Gast2aairInitialValues::pref, "p.u.", "Active-power reference"},
          }},
      };

      static_assert(GAST2AAIR_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
