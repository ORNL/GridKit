/**
 * @file DegovData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the DEGOV governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the DEGOV governor model.
      enum class DegovParameters : size_t
      {
        Trate, ///< \f$T^\mathrm{rate}\f$ Turbine-rating power base
        T1,    ///< \f$T_1\f$ First control-box time constant
        T2,    ///< \f$T_2\f$ Second control-box time constant
        T3,    ///< \f$T_3\f$ Control-box lead time constant
        K,     ///< \f$K\f$ Actuator gain
        T4,    ///< \f$T_4\f$ Actuator lead time constant
        T5,    ///< \f$T_5\f$ Actuator lag time constant
        T6,    ///< \f$T_6\f$ Actuator servo time constant
        Td,    ///< \f$T_D\f$ Engine transport delay
        Tmax,  ///< \f$T^{\max}\f$ Maximum engine torque
        Tmin,  ///< \f$T^{\min}\f$ Minimum engine torque
      };

      /// Buses for the DEGOV governor model.
      enum class DegovBuses : size_t
      {
      };

      /// Signal inputs for the DEGOV governor model.
      enum class DegovSignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
      };

      /// Signal outputs for the DEGOV governor model.
      enum class DegovSignalOutputs : size_t
      {
        pmech, ///< Required mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class DegovMonitorableVariables : size_t
      {
        pmech,  ///< Mechanical power output (system base)
        torque, ///< Engine torque (component base)
      };

      /// Initial values for the DEGOV governor model.
      enum class DegovInitialValues : size_t
      {
        pmech, ///< Mechanical power output
        speed, ///< Machine speed deviation
      };

      /**
       * @brief Model data for DEGOV: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Degov
       */
      template <typename real_type, typename index_type>
      using DegovData =
          ComponentData<real_type,
                        index_type,
                        DegovParameters,
                        DegovBuses,
                        DegovSignalInputs,
                        DegovSignalOutputs,
                        DegovMonitorableVariables,
                        DegovInitialValues>;

      /// Type of the manifest of the DEGOV data
      using DegovManifest = ComponentManifest<DegovParameters,
                                              DegovBuses,
                                              DegovSignalInputs,
                                              DegovSignalOutputs,
                                              DegovMonitorableVariables,
                                              DegovInitialValues>;

      /// Units, symbols and descriptions of the DEGOV data
      inline constexpr DegovManifest DEGOV_MANIFEST{
          .class_name     = "Degov",
          .description    = "Woodward diesel governor model with isochronous speed control",
          .parameters     = {{
              {DegovParameters::Trate, "MW", "T^\\mathrm{rate}", "Turbine-rating power base"},
              {DegovParameters::T1, "s", "T_1", "First control-box time constant"},
              {DegovParameters::T2, "s", "T_2", "Second control-box time constant"},
              {DegovParameters::T3, "s", "T_3", "Control-box lead time constant"},
              {DegovParameters::K, "p.u./s", "K", "Actuator gain"},
              {DegovParameters::T4, "s", "T_4", "Actuator lead time constant"},
              {DegovParameters::T5, "s", "T_5", "Actuator lag time constant"},
              {DegovParameters::T6, "s", "T_6", "Actuator servo time constant"},
              {DegovParameters::Td, "s", "T_D", "Engine transport delay"},
              {DegovParameters::Tmax, "p.u.", "T^{\\max}", "Maximum engine torque"},
              {DegovParameters::Tmin, "p.u.", "T^{\\min}", "Minimum engine torque"},
          }},
          .buses          = {},
          .inputs         = {{
              {DegovSignalInputs::speed, "Machine speed deviation"},
          }},
          .outputs        = {{
              {DegovSignalOutputs::pmech, "Mechanical power output"},
          }},
          .monitors       = {{
              {DegovMonitorableVariables::pmech, "p.u.", "Mechanical power output, system base"},
              {DegovMonitorableVariables::torque, "p.u.", "Engine torque, component base"},
          }},
          .initial_values = {{
              {DegovInitialValues::pmech, "p.u.", "Mechanical power output"},
              {DegovInitialValues::speed, "p.u.", "Machine speed deviation"},
          }},
      };

      static_assert(DEGOV_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
