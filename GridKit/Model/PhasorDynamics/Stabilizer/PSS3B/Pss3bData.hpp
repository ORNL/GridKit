/**
 * @file Pss3bData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the PSS3B stabilizer model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      /// Parameter keys for the PSS3B stabilizer model.
      enum class Pss3bParameters : size_t
      {
        K1,     ///< \f$K_{S1}\f$ First input gain
        T1,     ///< \f$T_1\f$ First input time constant
        Tw1,    ///< \f$T_{W1}\f$ First input washout time constant
        K2,     ///< \f$K_{S2}\f$ Second input gain
        T2,     ///< \f$T_2\f$ Second input time constant
        Tw2,    ///< \f$T_{W2}\f$ Second input washout time constant
        Tw3,    ///< \f$T_{W3}\f$ Common washout time constant
        A1,     ///< \f$A_1\f$ First filter numerator coefficient
        A2,     ///< \f$A_2\f$ First filter numerator coefficient
        A3,     ///< \f$A_3\f$ First filter denominator coefficient
        A4,     ///< \f$A_4\f$ First filter denominator coefficient
        A5,     ///< \f$A_5\f$ Second filter numerator coefficient
        A6,     ///< \f$A_6\f$ Second filter numerator coefficient
        A7,     ///< \f$A_7\f$ Second filter denominator coefficient
        A8,     ///< \f$A_8\f$ Second filter denominator coefficient
        Vstmax, ///< \f$V_S^{\max}\f$ Maximum stabilizer output
        Vstmin, ///< \f$V_S^{\min}\f$ Minimum stabilizer output
      };

      /// Buses for the PSS3B stabilizer model.
      enum class Pss3bBuses : size_t
      {
      };

      /// Signal inputs for the PSS3B stabilizer model.
      enum class Pss3bSignalInputs : size_t
      {
        input1, ///< Required first stabilizer input signal ID
        input2, ///< Optional second stabilizer input signal ID
      };

      /// Signal outputs for the PSS3B stabilizer model.
      enum class Pss3bSignalOutputs : size_t
      {
        output, ///< Optional limited stabilizer signal signal ID
      };

      /// Variables available through the monitor interface.
      enum class Pss3bMonitorableVariables : size_t
      {
        vss, ///< Limited stabilizer signal
      };

      /// Initial values for the PSS3B stabilizer model.
      enum class Pss3bInitialValues : size_t
      {
        output, ///< Limited stabilizer signal
        input1, ///< First stabilizer input
        input2, ///< Second stabilizer input
      };

      /**
       * @brief Model data for PSS3B: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Pss3b
       */
      template <typename real_type, typename index_type>
      using Pss3bData =
          ComponentData<real_type,
                        index_type,
                        Pss3bParameters,
                        Pss3bBuses,
                        Pss3bSignalInputs,
                        Pss3bSignalOutputs,
                        Pss3bMonitorableVariables,
                        Pss3bInitialValues>;

      /// Type of the manifest of the PSS3B data
      using Pss3bManifest = ComponentManifest<Pss3bParameters,
                                              Pss3bBuses,
                                              Pss3bSignalInputs,
                                              Pss3bSignalOutputs,
                                              Pss3bMonitorableVariables,
                                              Pss3bInitialValues>;

      /// Units, symbols and descriptions of the PSS3B data
      inline constexpr Pss3bManifest PSS3B_MANIFEST{
          .class_name     = "Pss3b",
          .description    = "IEEE PSS3B dual-input stabilizer model",
          .parameters     = {{
              {Pss3bParameters::K1, "p.u.", "K_{S1}", "First input gain"},
              {Pss3bParameters::T1, "s", "T_1", "First input time constant"},
              {Pss3bParameters::Tw1, "s", "T_{W1}", "First input washout time constant"},
              {Pss3bParameters::K2, "p.u.", "K_{S2}", "Second input gain"},
              {Pss3bParameters::T2, "s", "T_2", "Second input time constant"},
              {Pss3bParameters::Tw2, "s", "T_{W2}", "Second input washout time constant"},
              {Pss3bParameters::Tw3, "s", "T_{W3}", "Common washout time constant"},
              {Pss3bParameters::A1, "s", "A_1", "First filter numerator coefficient"},
              {Pss3bParameters::A2, "s^2", "A_2", "First filter numerator coefficient"},
              {Pss3bParameters::A3, "s", "A_3", "First filter denominator coefficient"},
              {Pss3bParameters::A4, "s^2", "A_4", "First filter denominator coefficient"},
              {Pss3bParameters::A5, "s", "A_5", "Second filter numerator coefficient"},
              {Pss3bParameters::A6, "s^2", "A_6", "Second filter numerator coefficient"},
              {Pss3bParameters::A7, "s", "A_7", "Second filter denominator coefficient"},
              {Pss3bParameters::A8, "s^2", "A_8", "Second filter denominator coefficient"},
              {Pss3bParameters::Vstmax, "p.u.", "V_S^{\\max}", "Maximum stabilizer output"},
              {Pss3bParameters::Vstmin, "p.u.", "V_S^{\\min}", "Minimum stabilizer output"},
          }},
          .buses          = {},
          .inputs         = {{
              {Pss3bSignalInputs::input1, "First stabilizer input"},
              {Pss3bSignalInputs::input2, "Second stabilizer input"},
          }},
          .outputs        = {{
              {Pss3bSignalOutputs::output, "Limited stabilizer signal"},
          }},
          .monitors       = {{
              {Pss3bMonitorableVariables::vss, "p.u.", "Limited stabilizer signal"},
          }},
          .initial_values = {{
              {Pss3bInitialValues::output, "p.u.", "Limited stabilizer signal"},
              {Pss3bInitialValues::input1, "p.u.", "First stabilizer input"},
              {Pss3bInitialValues::input2, "p.u.", "Second stabilizer input"},
          }},
      };

      static_assert(PSS3B_MANIFEST.complete());
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
