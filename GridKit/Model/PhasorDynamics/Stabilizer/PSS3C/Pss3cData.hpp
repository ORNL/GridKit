/**
 * @file Pss3cData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the PSS3C stabilizer model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      /// Parameter keys for the PSS3C stabilizer model.
      enum class Pss3cParameters : size_t
      {
        K1,              ///< \f$K_{S1}\f$ First input gain
        T1,              ///< \f$T_1\f$ First input time constant
        Tw1,             ///< \f$T_{W1}\f$ First input washout time constant
        K2,              ///< \f$K_{S2}\f$ Second input gain
        T2,              ///< \f$T_2\f$ Second input time constant
        Tw2,             ///< \f$T_{W2}\f$ Second input washout time constant
        Tw3,             ///< \f$T_{W3}\f$ Common washout time constant
        A1,              ///< \f$A_1\f$ First filter numerator coefficient
        A2,              ///< \f$A_2\f$ First filter numerator coefficient
        A3,              ///< \f$A_3\f$ First filter denominator coefficient
        A4,              ///< \f$A_4\f$ First filter denominator coefficient
        A5,              ///< \f$A_5\f$ Second filter numerator coefficient
        A6,              ///< \f$A_6\f$ Second filter numerator coefficient
        A7,              ///< \f$A_7\f$ Second filter denominator coefficient
        A8,              ///< \f$A_8\f$ Second filter denominator coefficient
        Vstmax,          ///< \f$V_S^{\max}\f$ Maximum stabilizer output
        Vstmin,          ///< \f$V_S^{\min}\f$ Minimum stabilizer output
        PSSActivation,   ///< \f$P_\mathrm{PSS}^\mathrm{on}\f$ Electrical power above which the output is active
        PSSDeactivation, ///< \f$P_\mathrm{PSS}^\mathrm{off}\f$ Electrical power below which the output is zero
        Tpgfilt,         ///< \f$T_\mathrm{pg}\f$ Output logic power filter time constant
      };

      /// Buses for the PSS3C stabilizer model.
      enum class Pss3cBuses : size_t
      {
      };

      /// Signal inputs for the PSS3C stabilizer model.
      enum class Pss3cSignalInputs : size_t
      {
        input1, ///< Required first stabilizer input signal ID
        input2, ///< Optional second stabilizer input signal ID
        pelec,  ///< Optional machine electrical power signal ID
      };

      /// Signal outputs for the PSS3C stabilizer model.
      enum class Pss3cSignalOutputs : size_t
      {
        output, ///< Optional limited stabilizer signal signal ID
      };

      /// Variables available through the monitor interface.
      enum class Pss3cMonitorableVariables : size_t
      {
        vss, ///< Limited stabilizer signal
      };

      /// Initial values for the PSS3C stabilizer model.
      enum class Pss3cInitialValues : size_t
      {
        output, ///< Limited stabilizer signal
        input1, ///< First stabilizer input
        input2, ///< Second stabilizer input
        pelec,  ///< Machine electrical power
      };

      /**
       * @brief Model data for PSS3C: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Pss3c
       */
      template <typename real_type, typename index_type>
      using Pss3cData =
          ComponentData<real_type,
                        index_type,
                        Pss3cParameters,
                        Pss3cBuses,
                        Pss3cSignalInputs,
                        Pss3cSignalOutputs,
                        Pss3cMonitorableVariables,
                        Pss3cInitialValues>;

      /// Type of the manifest of the PSS3C data
      using Pss3cManifest = ComponentManifest<Pss3cParameters,
                                              Pss3cBuses,
                                              Pss3cSignalInputs,
                                              Pss3cSignalOutputs,
                                              Pss3cMonitorableVariables,
                                              Pss3cInitialValues>;

      /// Units, symbols and descriptions of the PSS3C data
      inline constexpr Pss3cManifest PSS3C_MANIFEST{
          .class_name     = "Pss3c",
          .description    = "IEEE PSS3C dual-input stabilizer model",
          .parameters     = {{
              {Pss3cParameters::K1, "p.u.", "K_{S1}", "First input gain"},
              {Pss3cParameters::T1, "s", "T_1", "First input time constant"},
              {Pss3cParameters::Tw1, "s", "T_{W1}", "First input washout time constant"},
              {Pss3cParameters::K2, "p.u.", "K_{S2}", "Second input gain"},
              {Pss3cParameters::T2, "s", "T_2", "Second input time constant"},
              {Pss3cParameters::Tw2, "s", "T_{W2}", "Second input washout time constant"},
              {Pss3cParameters::Tw3, "s", "T_{W3}", "Common washout time constant"},
              {Pss3cParameters::A1, "s", "A_1", "First filter numerator coefficient"},
              {Pss3cParameters::A2, "s^2", "A_2", "First filter numerator coefficient"},
              {Pss3cParameters::A3, "s", "A_3", "First filter denominator coefficient"},
              {Pss3cParameters::A4, "s^2", "A_4", "First filter denominator coefficient"},
              {Pss3cParameters::A5, "s", "A_5", "Second filter numerator coefficient"},
              {Pss3cParameters::A6, "s^2", "A_6", "Second filter numerator coefficient"},
              {Pss3cParameters::A7, "s", "A_7", "Second filter denominator coefficient"},
              {Pss3cParameters::A8, "s^2", "A_8", "Second filter denominator coefficient"},
              {Pss3cParameters::Vstmax, "p.u.", "V_S^{\\max}", "Maximum stabilizer output"},
              {Pss3cParameters::Vstmin, "p.u.", "V_S^{\\min}", "Minimum stabilizer output"},
              {Pss3cParameters::PSSActivation, "MW", "P_\\mathrm{PSS}^\\mathrm{on}", "Electrical power above which the output is active"},
              {Pss3cParameters::PSSDeactivation, "MW", "P_\\mathrm{PSS}^\\mathrm{off}", "Electrical power below which the output is zero"},
              {Pss3cParameters::Tpgfilt, "s", "T_\\mathrm{pg}", "Output logic power filter time constant"},
          }},
          .buses          = {},
          .inputs         = {{
              {Pss3cSignalInputs::input1, "First stabilizer input"},
              {Pss3cSignalInputs::input2, "Second stabilizer input"},
              {Pss3cSignalInputs::pelec, "Machine electrical power"},
          }},
          .outputs        = {{
              {Pss3cSignalOutputs::output, "Limited stabilizer signal"},
          }},
          .monitors       = {{
              {Pss3cMonitorableVariables::vss, "p.u.", "Limited stabilizer signal"},
          }},
          .initial_values = {{
              {Pss3cInitialValues::output, "p.u.", "Limited stabilizer signal"},
              {Pss3cInitialValues::input1, "p.u.", "First stabilizer input"},
              {Pss3cInitialValues::input2, "p.u.", "Second stabilizer input"},
              {Pss3cInitialValues::pelec, "p.u.", "Machine electrical power"},
          }},
      };

      static_assert(PSS3C_MANIFEST.complete());
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
