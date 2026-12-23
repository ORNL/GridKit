/**
 * @file Pss5cData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the PSS5C stabilizer model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      /// Parameter keys for the PSS5C stabilizer model.
      enum class Pss5cParameters : size_t
      {
        KVL,     ///< \f$K_\mathrm{VL}\f$ Very low band gain
        FVL,     ///< \f$F_\mathrm{VL}\f$ Very low band central frequency
        VVVLmax, ///< \f$V_\mathrm{VL}^{\max}\f$ Very low band upper limit
        VVVLmin, ///< \f$V_\mathrm{VL}^{\min}\f$ Very low band lower limit
        KL,      ///< \f$K_\mathrm{L}\f$ Low band gain
        FL,      ///< \f$F_\mathrm{L}\f$ Low band central frequency
        VLmax,   ///< \f$V_\mathrm{L}^{\max}\f$ Low band upper limit
        VLmin,   ///< \f$V_\mathrm{L}^{\min}\f$ Low band lower limit
        KI,      ///< \f$K_\mathrm{I}\f$ Intermediate band gain
        FI,      ///< \f$F_\mathrm{I}\f$ Intermediate band central frequency
        VImax,   ///< \f$V_\mathrm{I}^{\max}\f$ Intermediate band upper limit
        VImin,   ///< \f$V_\mathrm{I}^{\min}\f$ Intermediate band lower limit
        KH,      ///< \f$K_\mathrm{H}\f$ High band gain
        FH,      ///< \f$F_\mathrm{H}\f$ High band central frequency
        VHmax,   ///< \f$V_\mathrm{H}^{\max}\f$ High band upper limit
        VHmin,   ///< \f$V_\mathrm{H}^{\min}\f$ High band lower limit
        k1,      ///< \f$k_1\f$ First frequency coefficient
        k2,      ///< \f$k_2\f$ Second frequency coefficient
        k3,      ///< \f$k_3\f$ Third frequency coefficient
        Vstmax,  ///< \f$V_\mathrm{ST}^{\max}\f$ Maximum stabilizer output
        Vstmin,  ///< \f$V_\mathrm{ST}^{\min}\f$ Minimum stabilizer output
      };

      /// Buses for the PSS5C stabilizer model.
      enum class Pss5cBuses : size_t
      {
      };

      /// Signal inputs for the PSS5C stabilizer model.
      enum class Pss5cSignalInputs : size_t
      {
        speed, ///< Required machine speed deviation signal ID
      };

      /// Signal outputs for the PSS5C stabilizer model.
      enum class Pss5cSignalOutputs : size_t
      {
        output, ///< Optional limited stabilizer signal signal ID
      };

      /// Variables available through the monitor interface.
      enum class Pss5cMonitorableVariables : size_t
      {
        vss, ///< Limited stabilizer signal
        wli, ///< Very low, low, and intermediate band input
        wh,  ///< High band input
      };

      /// Initial values for the PSS5C stabilizer model.
      enum class Pss5cInitialValues : size_t
      {
        output, ///< Limited stabilizer signal
        speed,  ///< Machine speed deviation
      };

      /**
       * @brief Model data for PSS5C: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Pss5c
       */
      template <typename real_type, typename index_type>
      using Pss5cData =
          ComponentData<real_type,
                        index_type,
                        Pss5cParameters,
                        Pss5cBuses,
                        Pss5cSignalInputs,
                        Pss5cSignalOutputs,
                        Pss5cMonitorableVariables,
                        Pss5cInitialValues>;

      /// Type of the manifest of the PSS5C data
      using Pss5cManifest = ComponentManifest<Pss5cParameters,
                                              Pss5cBuses,
                                              Pss5cSignalInputs,
                                              Pss5cSignalOutputs,
                                              Pss5cMonitorableVariables,
                                              Pss5cInitialValues>;

      /// Units, symbols and descriptions of the PSS5C data
      inline constexpr Pss5cManifest PSS5C_MANIFEST{
          .class_name     = "Pss5c",
          .description    = "IEEE PSS5C multi-band stabilizer model",
          .parameters     = {{
              {Pss5cParameters::KVL, "p.u.", "K_\\mathrm{VL}", "Very low band gain"},
              {Pss5cParameters::FVL, "Hz", "F_\\mathrm{VL}", "Very low band central frequency"},
              {Pss5cParameters::VVVLmax, "p.u.", "V_\\mathrm{VL}^{\\max}", "Very low band upper limit"},
              {Pss5cParameters::VVVLmin, "p.u.", "V_\\mathrm{VL}^{\\min}", "Very low band lower limit"},
              {Pss5cParameters::KL, "p.u.", "K_\\mathrm{L}", "Low band gain"},
              {Pss5cParameters::FL, "Hz", "F_\\mathrm{L}", "Low band central frequency"},
              {Pss5cParameters::VLmax, "p.u.", "V_\\mathrm{L}^{\\max}", "Low band upper limit"},
              {Pss5cParameters::VLmin, "p.u.", "V_\\mathrm{L}^{\\min}", "Low band lower limit"},
              {Pss5cParameters::KI, "p.u.", "K_\\mathrm{I}", "Intermediate band gain"},
              {Pss5cParameters::FI, "Hz", "F_\\mathrm{I}", "Intermediate band central frequency"},
              {Pss5cParameters::VImax, "p.u.", "V_\\mathrm{I}^{\\max}", "Intermediate band upper limit"},
              {Pss5cParameters::VImin, "p.u.", "V_\\mathrm{I}^{\\min}", "Intermediate band lower limit"},
              {Pss5cParameters::KH, "p.u.", "K_\\mathrm{H}", "High band gain"},
              {Pss5cParameters::FH, "Hz", "F_\\mathrm{H}", "High band central frequency"},
              {Pss5cParameters::VHmax, "p.u.", "V_\\mathrm{H}^{\\max}", "High band upper limit"},
              {Pss5cParameters::VHmin, "p.u.", "V_\\mathrm{H}^{\\min}", "High band lower limit"},
              {Pss5cParameters::k1, "rad", "k_1", "First frequency coefficient"},
              {Pss5cParameters::k2, "rad", "k_2", "Second frequency coefficient"},
              {Pss5cParameters::k3, "rad", "k_3", "Third frequency coefficient"},
              {Pss5cParameters::Vstmax, "p.u.", "V_\\mathrm{ST}^{\\max}", "Maximum stabilizer output"},
              {Pss5cParameters::Vstmin, "p.u.", "V_\\mathrm{ST}^{\\min}", "Minimum stabilizer output"},
          }},
          .buses          = {},
          .inputs         = {{
              {Pss5cSignalInputs::speed, "Machine speed deviation"},
          }},
          .outputs        = {{
              {Pss5cSignalOutputs::output, "Limited stabilizer signal"},
          }},
          .monitors       = {{
              {Pss5cMonitorableVariables::vss, "p.u.", "Limited stabilizer signal"},
              {Pss5cMonitorableVariables::wli, "p.u.", "Very low, low, and intermediate band input"},
              {Pss5cMonitorableVariables::wh, "p.u.", "High band input"},
          }},
          .initial_values = {{
              {Pss5cInitialValues::output, "p.u.", "Limited stabilizer signal"},
              {Pss5cInitialValues::speed, "p.u.", "Machine speed deviation"},
          }},
      };

      static_assert(PSS5C_MANIFEST.complete());
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
