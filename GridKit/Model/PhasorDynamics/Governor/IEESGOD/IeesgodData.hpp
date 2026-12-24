/**
 * @file IeesgodData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the IEESGOD governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the IEESGOD governor model.
      enum class IeesgodParameters : size_t
      {
        Trate, ///< \f$T^\mathrm{rate}\f$ Turbine-rating power base
        T1,    ///< \f$T_1\f$ Controller lag time constant
        T2,    ///< \f$T_2\f$ Controller lead time constant
        T3,    ///< \f$T_3\f$ Governor lag time constant
        T4,    ///< \f$T_4\f$ Steam inlet delay time constant
        T5,    ///< \f$T_5\f$ Reheater delay time constant
        T6,    ///< \f$T_6\f$ Pressure stage delay time constant
        K1,    ///< \f$K_1\f$ Inverse of the speed regulation
        K2,    ///< \f$K_2\f$ Reheated power fraction
        K3,    ///< \f$K_3\f$ Second reheated power fraction
        Pmax,  ///< \f$P^{\max}\f$ Maximum turbine power
        Pmin,  ///< \f$P^{\min}\f$ Minimum turbine power
        dbH,   ///< \f$D_H\f$ Upper speed deadband
        dbL,   ///< \f$D_L\f$ Lower speed deadband
      };

      /// Buses for the IEESGOD governor model.
      enum class IeesgodBuses : size_t
      {
      };

      /// Signal inputs for the IEESGOD governor model.
      enum class IeesgodSignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        pref,  ///< Optional active-power reference signal ID
        paux,  ///< Optional auxiliary power input signal ID
      };

      /// Signal outputs for the IEESGOD governor model.
      enum class IeesgodSignalOutputs : size_t
      {
        pmech, ///< Required mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class IeesgodMonitorableVariables : size_t
      {
        pmech, ///< Mechanical power output (system base)
        valve, ///< Limited power demand (component base)
      };

      /// Initial values for the IEESGOD governor model.
      enum class IeesgodInitialValues : size_t
      {
        pmech, ///< Mechanical power output
        speed, ///< Machine speed deviation
        paux,  ///< Auxiliary power input
        pref,  ///< Active-power reference
      };

      /**
       * @brief Model data for IEESGOD: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Ieesgod
       */
      template <typename real_type, typename index_type>
      using IeesgodData =
          ComponentData<real_type,
                        index_type,
                        IeesgodParameters,
                        IeesgodBuses,
                        IeesgodSignalInputs,
                        IeesgodSignalOutputs,
                        IeesgodMonitorableVariables,
                        IeesgodInitialValues>;

      /// Type of the manifest of the IEESGOD data
      using IeesgodManifest = ComponentManifest<IeesgodParameters,
                                                IeesgodBuses,
                                                IeesgodSignalInputs,
                                                IeesgodSignalOutputs,
                                                IeesgodMonitorableVariables,
                                                IeesgodInitialValues>;

      /// Units, symbols and descriptions of the IEESGOD data
      inline constexpr IeesgodManifest IEESGOD_MANIFEST{
          .class_name     = "Ieesgod",
          .description    = "Steam turbine-governor model with a speed deadband, a filtered droop and three turbine stages",
          .parameters     = {{
              {IeesgodParameters::Trate, "MW", "T^\\mathrm{rate}", "Turbine-rating power base"},
              {IeesgodParameters::T1, "s", "T_1", "Controller lag time constant"},
              {IeesgodParameters::T2, "s", "T_2", "Controller lead time constant"},
              {IeesgodParameters::T3, "s", "T_3", "Governor lag time constant"},
              {IeesgodParameters::T4, "s", "T_4", "Steam inlet delay time constant"},
              {IeesgodParameters::T5, "s", "T_5", "Reheater delay time constant"},
              {IeesgodParameters::T6, "s", "T_6", "Pressure stage delay time constant"},
              {IeesgodParameters::K1, "p.u.", "K_1", "Inverse of the speed regulation"},
              {IeesgodParameters::K2, "p.u.", "K_2", "Reheated power fraction"},
              {IeesgodParameters::K3, "p.u.", "K_3", "Second reheated power fraction"},
              {IeesgodParameters::Pmax, "p.u.", "P^{\\max}", "Maximum turbine power"},
              {IeesgodParameters::Pmin, "p.u.", "P^{\\min}", "Minimum turbine power"},
              {IeesgodParameters::dbH, "p.u.", "D_H", "Upper speed deadband"},
              {IeesgodParameters::dbL, "p.u.", "D_L", "Lower speed deadband"},
          }},
          .buses          = {},
          .inputs         = {{
              {IeesgodSignalInputs::speed, "Machine speed deviation"},
              {IeesgodSignalInputs::pref, "Active-power reference, system base"},
              {IeesgodSignalInputs::paux, "Auxiliary power input, system base"},
          }},
          .outputs        = {{
              {IeesgodSignalOutputs::pmech, "Mechanical power output"},
          }},
          .monitors       = {{
              {IeesgodMonitorableVariables::pmech, "p.u.", "Mechanical power output, system base"},
              {IeesgodMonitorableVariables::valve, "p.u.", "Limited power demand, component base"},
          }},
          .initial_values = {{
              {IeesgodInitialValues::pmech, "p.u.", "Mechanical power output"},
              {IeesgodInitialValues::speed, "p.u.", "Machine speed deviation"},
              {IeesgodInitialValues::paux, "p.u.", "Auxiliary power input"},
              {IeesgodInitialValues::pref, "p.u.", "Active-power reference"},
          }},
      };

      static_assert(IEESGOD_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
