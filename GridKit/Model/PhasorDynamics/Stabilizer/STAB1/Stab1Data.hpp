/**
 * @file Stab1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the STAB1 stabilizer model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      /// Parameter keys for the STAB1 stabilizer model.
      enum class Stab1Parameters : size_t
      {
        K_T,   ///< \f$\left(\dfrac{K}{T}\right)\f$ Washout gain over its time constant
        T,     ///< \f$T\f$ Washout time constant
        T1_T3, ///< \f$\left(\dfrac{T_1}{T_3}\right)\f$ First lead-lag time constant ratio
        T3,    ///< \f$T_3\f$ First lead-lag denominator time constant
        T2_T4, ///< \f$\left(\dfrac{T_2}{T_4}\right)\f$ Second lead-lag time constant ratio
        T4,    ///< \f$T_4\f$ Second lead-lag denominator time constant
        Hlim,  ///< \f$H^\mathrm{lim}\f$ Stabilizer output limit
      };

      /// Buses for the STAB1 stabilizer model.
      enum class Stab1Buses : size_t
      {
      };

      /// Signal inputs for the STAB1 stabilizer model.
      enum class Stab1SignalInputs : size_t
      {
        speed, ///< Required machine speed deviation signal ID
      };

      /// Signal outputs for the STAB1 stabilizer model.
      enum class Stab1SignalOutputs : size_t
      {
        output, ///< Optional limited stabilizer signal signal ID
      };

      /// Variables available through the monitor interface.
      enum class Stab1MonitorableVariables : size_t
      {
        vss, ///< Limited stabilizer signal
      };

      /// Initial values for the STAB1 stabilizer model.
      enum class Stab1InitialValues : size_t
      {
        output, ///< Limited stabilizer signal
        speed,  ///< Machine speed deviation
      };

      /**
       * @brief Model data for STAB1: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Stab1
       */
      template <typename real_type, typename index_type>
      using Stab1Data =
          ComponentData<real_type,
                        index_type,
                        Stab1Parameters,
                        Stab1Buses,
                        Stab1SignalInputs,
                        Stab1SignalOutputs,
                        Stab1MonitorableVariables,
                        Stab1InitialValues>;

      /// Type of the manifest of the STAB1 data
      using Stab1Manifest = ComponentManifest<Stab1Parameters,
                                              Stab1Buses,
                                              Stab1SignalInputs,
                                              Stab1SignalOutputs,
                                              Stab1MonitorableVariables,
                                              Stab1InitialValues>;

      /// Units, symbols and descriptions of the STAB1 data
      inline constexpr Stab1Manifest STAB1_MANIFEST{
          .class_name     = "Stab1",
          .description    = "Speed-sensitive stabilizer model with a washout and two lead-lags",
          .parameters     = {{
              {Stab1Parameters::K_T, "1/s", "\\left(\\dfrac{K}{T}\\right)", "Washout gain over its time constant"},
              {Stab1Parameters::T, "s", "T", "Washout time constant"},
              {Stab1Parameters::T1_T3, "-", "\\left(\\dfrac{T_1}{T_3}\\right)", "First lead-lag time constant ratio"},
              {Stab1Parameters::T3, "s", "T_3", "First lead-lag denominator time constant"},
              {Stab1Parameters::T2_T4, "-", "\\left(\\dfrac{T_2}{T_4}\\right)", "Second lead-lag time constant ratio"},
              {Stab1Parameters::T4, "s", "T_4", "Second lead-lag denominator time constant"},
              {Stab1Parameters::Hlim, "p.u.", "H^\\mathrm{lim}", "Stabilizer output limit"},
          }},
          .buses          = {},
          .inputs         = {{
              {Stab1SignalInputs::speed, "Machine speed deviation"},
          }},
          .outputs        = {{
              {Stab1SignalOutputs::output, "Limited stabilizer signal"},
          }},
          .monitors       = {{
              {Stab1MonitorableVariables::vss, "p.u.", "Limited stabilizer signal"},
          }},
          .initial_values = {{
              {Stab1InitialValues::output, "p.u.", "Limited stabilizer signal"},
              {Stab1InitialValues::speed, "p.u.", "Machine speed deviation"},
          }},
      };

      static_assert(STAB1_MANIFEST.complete());
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
