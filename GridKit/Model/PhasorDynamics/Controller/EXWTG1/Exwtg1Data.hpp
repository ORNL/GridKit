/**
 * @file Exwtg1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the EXWTG1 rotor-resistance control model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Parameter keys for the EXWTG1 rotor-resistance control model.
      enum class Exwtg1Parameters : size_t
      {
        mva,  ///< \f$S^\mathrm{base}\f$ Component power base
        Ta,   ///< \f$T_A\f$ Voltage regulator time constant
        Kdp,  ///< \f$K_\mathrm{DP}\f$ Power derivative gain
        Tdp,  ///< \f$T_\mathrm{DP}\f$ Power derivative washout time constant
        Kw,   ///< \f$K_W\f$ Speed regulator gain
        Tw1,  ///< \f$T_{W1}\f$ Speed regulator numerator time constant
        Tw2,  ///< \f$T_{W2}\f$ Speed regulator denominator time constant
        Rmax, ///< \f$R^{\max}\f$ Maximum external rotor resistance
        Rmin, ///< \f$R^{\min}\f$ Minimum external rotor resistance
      };

      /// Buses for the EXWTG1 rotor-resistance control model.
      enum class Exwtg1Buses : size_t
      {
      };

      /// Signal inputs for the EXWTG1 rotor-resistance control model.
      enum class Exwtg1SignalInputs : size_t
      {
        speed, ///< Required rotor speed deviation signal ID
        pelec, ///< Required electrical power signal ID
        wref,  ///< Optional speed reference, deviation from synchronous speed signal ID
        rref,  ///< Optional external rotor resistance reference signal ID
      };

      /// Signal outputs for the EXWTG1 rotor-resistance control model.
      enum class Exwtg1SignalOutputs : size_t
      {
        rext, ///< Required external rotor resistance output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Exwtg1MonitorableVariables : size_t
      {
        rext, ///< External rotor resistance output (component base)
      };

      /// Initial values for the EXWTG1 rotor-resistance control model.
      enum class Exwtg1InitialValues : size_t
      {
        rext,  ///< External rotor resistance output
        speed, ///< Rotor speed deviation
        pelec, ///< Electrical power
        wref,  ///< Speed reference, deviation from synchronous speed
        rref,  ///< External rotor resistance reference
      };

      /**
       * @brief Model data for EXWTG1: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Exwtg1
       */
      template <typename real_type, typename index_type>
      using Exwtg1Data =
          ComponentData<real_type,
                        index_type,
                        Exwtg1Parameters,
                        Exwtg1Buses,
                        Exwtg1SignalInputs,
                        Exwtg1SignalOutputs,
                        Exwtg1MonitorableVariables,
                        Exwtg1InitialValues>;

      /// Type of the manifest of the EXWTG1 data
      using Exwtg1Manifest = ComponentManifest<Exwtg1Parameters,
                                               Exwtg1Buses,
                                               Exwtg1SignalInputs,
                                               Exwtg1SignalOutputs,
                                               Exwtg1MonitorableVariables,
                                               Exwtg1InitialValues>;

      /// Units, symbols and descriptions of the EXWTG1 data
      inline constexpr Exwtg1Manifest EXWTG1_MANIFEST{
          .class_name     = "Exwtg1",
          .description    = "Rotor-resistance control model of a wound-rotor induction generator",
          .parameters     = {{
              {Exwtg1Parameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {Exwtg1Parameters::Ta, "s", "T_A", "Voltage regulator time constant"},
              {Exwtg1Parameters::Kdp, "s", "K_\\mathrm{DP}", "Power derivative gain"},
              {Exwtg1Parameters::Tdp, "s", "T_\\mathrm{DP}", "Power derivative washout time constant"},
              {Exwtg1Parameters::Kw, "p.u.", "K_W", "Speed regulator gain"},
              {Exwtg1Parameters::Tw1, "s", "T_{W1}", "Speed regulator numerator time constant"},
              {Exwtg1Parameters::Tw2, "s", "T_{W2}", "Speed regulator denominator time constant"},
              {Exwtg1Parameters::Rmax, "p.u.", "R^{\\max}", "Maximum external rotor resistance"},
              {Exwtg1Parameters::Rmin, "p.u.", "R^{\\min}", "Minimum external rotor resistance"},
          }},
          .buses          = {},
          .inputs         = {{
              {Exwtg1SignalInputs::speed, "Rotor speed deviation"},
              {Exwtg1SignalInputs::pelec, "Electrical power, system base"},
              {Exwtg1SignalInputs::wref, "Speed reference, deviation from synchronous speed"},
              {Exwtg1SignalInputs::rref, "External rotor resistance reference"},
          }},
          .outputs        = {{
              {Exwtg1SignalOutputs::rext, "External rotor resistance output"},
          }},
          .monitors       = {{
              {Exwtg1MonitorableVariables::rext, "p.u.", "External rotor resistance output, component base"},
          }},
          .initial_values = {{
              {Exwtg1InitialValues::rext, "p.u.", "External rotor resistance output"},
              {Exwtg1InitialValues::speed, "p.u.", "Rotor speed deviation"},
              {Exwtg1InitialValues::pelec, "p.u.", "Electrical power"},
              {Exwtg1InitialValues::wref, "p.u.", "Speed reference, deviation from synchronous speed"},
              {Exwtg1InitialValues::rref, "p.u.", "External rotor resistance reference"},
          }},
      };

      static_assert(EXWTG1_MANIFEST.complete());
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
