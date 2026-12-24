/**
 * @file Pss1aData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the PSS1A stabilizer model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      /// Parameter keys for the PSS1A stabilizer model.
      enum class Pss1aParameters : size_t
      {
        A1,    ///< \f$A_1\f$ Notch denominator coefficient
        A2,    ///< \f$A_2\f$ Notch denominator coefficient
        T1,    ///< \f$T_1\f$ First lead-lag numerator time constant
        T2,    ///< \f$T_2\f$ First lead-lag denominator time constant
        T3,    ///< \f$T_3\f$ Second lead-lag numerator time constant
        T4,    ///< \f$T_4\f$ Second lead-lag denominator time constant
        T5,    ///< \f$T_5\f$ Washout time constant
        T6,    ///< \f$T_6\f$ Transducer time constant
        Ks,    ///< \f$K_\mathrm{s}\f$ Stabilizer gain
        Lsmax, ///< \f$L_\mathrm{s}^{\max}\f$ Maximum stabilizer output
        Lsmin, ///< \f$L_\mathrm{s}^{\min}\f$ Minimum stabilizer output
        Vcu,   ///< \f$V_\mathrm{cu}\f$ Upper cutout threshold
        Vcl,   ///< \f$V_\mathrm{cl}\f$ Lower cutout threshold
      };

      /// Buses for the PSS1A stabilizer model.
      enum class Pss1aBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the PSS1A stabilizer model.
      enum class Pss1aSignalInputs : size_t
      {
        input, ///< Required stabilizer input signal ID
        vct,   ///< Optional cutout signal signal ID
      };

      /// Signal outputs for the PSS1A stabilizer model.
      enum class Pss1aSignalOutputs : size_t
      {
        output, ///< Optional limited stabilizer signal signal ID
      };

      /// Variables available through the monitor interface.
      enum class Pss1aMonitorableVariables : size_t
      {
        vss, ///< Limited stabilizer signal
      };

      /// Initial values for the PSS1A stabilizer model.
      enum class Pss1aInitialValues : size_t
      {
        output, ///< Limited stabilizer signal
        input,  ///< Stabilizer input
        vct,    ///< Cutout signal
      };

      /**
       * @brief Model data for PSS1A: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Pss1a
       */
      template <typename real_type, typename index_type>
      using Pss1aData =
          ComponentData<real_type,
                        index_type,
                        Pss1aParameters,
                        Pss1aBuses,
                        Pss1aSignalInputs,
                        Pss1aSignalOutputs,
                        Pss1aMonitorableVariables,
                        Pss1aInitialValues>;

      /// Type of the manifest of the PSS1A data
      using Pss1aManifest = ComponentManifest<Pss1aParameters,
                                              Pss1aBuses,
                                              Pss1aSignalInputs,
                                              Pss1aSignalOutputs,
                                              Pss1aMonitorableVariables,
                                              Pss1aInitialValues>;

      /// Units, symbols and descriptions of the PSS1A data
      inline constexpr Pss1aManifest PSS1A_MANIFEST{
          .class_name     = "Pss1a",
          .description    = "IEEE PSS1A single-input stabilizer model",
          .parameters     = {{
              {Pss1aParameters::A1, "s", "A_1", "Notch denominator coefficient"},
              {Pss1aParameters::A2, "s^2", "A_2", "Notch denominator coefficient"},
              {Pss1aParameters::T1, "s", "T_1", "First lead-lag numerator time constant"},
              {Pss1aParameters::T2, "s", "T_2", "First lead-lag denominator time constant"},
              {Pss1aParameters::T3, "s", "T_3", "Second lead-lag numerator time constant"},
              {Pss1aParameters::T4, "s", "T_4", "Second lead-lag denominator time constant"},
              {Pss1aParameters::T5, "s", "T_5", "Washout time constant"},
              {Pss1aParameters::T6, "s", "T_6", "Transducer time constant"},
              {Pss1aParameters::Ks, "p.u.", "K_\\mathrm{s}", "Stabilizer gain"},
              {Pss1aParameters::Lsmax, "p.u.", "L_\\mathrm{s}^{\\max}", "Maximum stabilizer output"},
              {Pss1aParameters::Lsmin, "p.u.", "L_\\mathrm{s}^{\\min}", "Minimum stabilizer output"},
              {Pss1aParameters::Vcu, "p.u.", "V_\\mathrm{cu}", "Upper cutout threshold"},
              {Pss1aParameters::Vcl, "p.u.", "V_\\mathrm{cl}", "Lower cutout threshold"},
          }},
          .buses          = {{
              {Pss1aBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Pss1aSignalInputs::input, "Stabilizer input"},
              {Pss1aSignalInputs::vct, "Cutout signal"},
          }},
          .outputs        = {{
              {Pss1aSignalOutputs::output, "Limited stabilizer signal"},
          }},
          .monitors       = {{
              {Pss1aMonitorableVariables::vss, "p.u.", "Limited stabilizer signal"},
          }},
          .initial_values = {{
              {Pss1aInitialValues::output, "p.u.", "Limited stabilizer signal"},
              {Pss1aInitialValues::input, "p.u.", "Stabilizer input"},
              {Pss1aInitialValues::vct, "p.u.", "Cutout signal"},
          }},
      };

      static_assert(PSS1A_MANIFEST.complete());
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
