/**
 * @file Pss2aData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the PSS2A stabilizer model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      /// Parameter keys for the PSS2A stabilizer model.
      enum class Pss2aParameters : size_t
      {
        mva,    ///< \f$S^\mathrm{mach}\f$ Machine power base
        M,      ///< \f$M\f$ Ramp-tracking filter denominator exponent
        N,      ///< \f$N\f$ Ramp-tracking filter exponent
        Tw1,    ///< \f$T_{W1}\f$ First washout time constant of the speed input
        Tw2,    ///< \f$T_{W2}\f$ Second washout time constant of the speed input
        T6,     ///< \f$T_6\f$ Speed transducer time constant
        Tw3,    ///< \f$T_{W3}\f$ First washout time constant of the power input
        Tw4,    ///< \f$T_{W4}\f$ Second washout time constant of the power input
        T7,     ///< \f$T_7\f$ Power transducer time constant
        Ks2,    ///< \f$K_{S2}\f$ Power transducer gain
        Ks3,    ///< \f$K_{S3}\f$ Power gain into the ramp-tracking filter
        T8,     ///< \f$T_8\f$ Ramp-tracking filter lead time constant
        T9,     ///< \f$T_9\f$ Ramp-tracking filter lag time constant
        Ks1,    ///< \f$K_{S1}\f$ Stabilizer gain
        T1,     ///< \f$T_1\f$ First lead-lag numerator time constant
        T2,     ///< \f$T_2\f$ First lead-lag denominator time constant
        T3,     ///< \f$T_3\f$ Second lead-lag numerator time constant
        T4,     ///< \f$T_4\f$ Second lead-lag denominator time constant
        Vstmax, ///< \f$V_\mathrm{ST}^{\max}\f$ Maximum stabilizer output
        Vstmin, ///< \f$V_\mathrm{ST}^{\min}\f$ Minimum stabilizer output
        A,      ///< \f$A\f$ Third lead-lag steady-state gain
        Ta,     ///< \f$T_A\f$ Third lead-lag numerator time constant
        Tb,     ///< \f$T_B\f$ Third lead-lag denominator time constant
        Ks4,    ///< \f$K_{S4}\f$ Power gain after the ramp-tracking filter
      };

      /// Buses for the PSS2A stabilizer model.
      enum class Pss2aBuses : size_t
      {
      };

      /// Signal inputs for the PSS2A stabilizer model.
      enum class Pss2aSignalInputs : size_t
      {
        speed, ///< Required machine speed deviation signal ID
        pelec, ///< Required machine electrical power signal ID
      };

      /// Signal outputs for the PSS2A stabilizer model.
      enum class Pss2aSignalOutputs : size_t
      {
        output, ///< Optional limited stabilizer signal signal ID
      };

      /// Variables available through the monitor interface.
      enum class Pss2aMonitorableVariables : size_t
      {
        vss, ///< Limited stabilizer signal
        vrt, ///< Ramp-tracking filter output
      };

      /// Initial values for the PSS2A stabilizer model.
      enum class Pss2aInitialValues : size_t
      {
        output, ///< Limited stabilizer signal
        speed,  ///< Machine speed deviation
        pelec,  ///< Machine electrical power
      };

      /**
       * @brief Model data for PSS2A: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Pss2a
       */
      template <typename real_type, typename index_type>
      using Pss2aData =
          ComponentData<real_type,
                        index_type,
                        Pss2aParameters,
                        Pss2aBuses,
                        Pss2aSignalInputs,
                        Pss2aSignalOutputs,
                        Pss2aMonitorableVariables,
                        Pss2aInitialValues>;

      /// Type of the manifest of the PSS2A data
      using Pss2aManifest = ComponentManifest<Pss2aParameters,
                                              Pss2aBuses,
                                              Pss2aSignalInputs,
                                              Pss2aSignalOutputs,
                                              Pss2aMonitorableVariables,
                                              Pss2aInitialValues>;

      /// Units, symbols and descriptions of the PSS2A data
      inline constexpr Pss2aManifest PSS2A_MANIFEST{
          .class_name     = "Pss2a",
          .description    = "IEEE PSS2A dual-input stabilizer model",
          .parameters     = {{
              {Pss2aParameters::mva, "MVA", "S^\\mathrm{mach}", "Machine power base"},
              {Pss2aParameters::M, "integer", "M", "Ramp-tracking filter denominator exponent"},
              {Pss2aParameters::N, "integer", "N", "Ramp-tracking filter exponent"},
              {Pss2aParameters::Tw1, "s", "T_{W1}", "First washout time constant of the speed input"},
              {Pss2aParameters::Tw2, "s", "T_{W2}", "Second washout time constant of the speed input"},
              {Pss2aParameters::T6, "s", "T_6", "Speed transducer time constant"},
              {Pss2aParameters::Tw3, "s", "T_{W3}", "First washout time constant of the power input"},
              {Pss2aParameters::Tw4, "s", "T_{W4}", "Second washout time constant of the power input"},
              {Pss2aParameters::T7, "s", "T_7", "Power transducer time constant"},
              {Pss2aParameters::Ks2, "p.u.", "K_{S2}", "Power transducer gain"},
              {Pss2aParameters::Ks3, "p.u.", "K_{S3}", "Power gain into the ramp-tracking filter"},
              {Pss2aParameters::T8, "s", "T_8", "Ramp-tracking filter lead time constant"},
              {Pss2aParameters::T9, "s", "T_9", "Ramp-tracking filter lag time constant"},
              {Pss2aParameters::Ks1, "p.u.", "K_{S1}", "Stabilizer gain"},
              {Pss2aParameters::T1, "s", "T_1", "First lead-lag numerator time constant"},
              {Pss2aParameters::T2, "s", "T_2", "First lead-lag denominator time constant"},
              {Pss2aParameters::T3, "s", "T_3", "Second lead-lag numerator time constant"},
              {Pss2aParameters::T4, "s", "T_4", "Second lead-lag denominator time constant"},
              {Pss2aParameters::Vstmax, "p.u.", "V_\\mathrm{ST}^{\\max}", "Maximum stabilizer output"},
              {Pss2aParameters::Vstmin, "p.u.", "V_\\mathrm{ST}^{\\min}", "Minimum stabilizer output"},
              {Pss2aParameters::A, "p.u.", "A", "Third lead-lag steady-state gain"},
              {Pss2aParameters::Ta, "s", "T_A", "Third lead-lag numerator time constant"},
              {Pss2aParameters::Tb, "s", "T_B", "Third lead-lag denominator time constant"},
              {Pss2aParameters::Ks4, "p.u.", "K_{S4}", "Power gain after the ramp-tracking filter"},
          }},
          .buses          = {},
          .inputs         = {{
              {Pss2aSignalInputs::speed, "Machine speed deviation"},
              {Pss2aSignalInputs::pelec, "Machine electrical power, system base"},
          }},
          .outputs        = {{
              {Pss2aSignalOutputs::output, "Limited stabilizer signal"},
          }},
          .monitors       = {{
              {Pss2aMonitorableVariables::vss, "p.u.", "Limited stabilizer signal"},
              {Pss2aMonitorableVariables::vrt, "p.u.", "Ramp-tracking filter output"},
          }},
          .initial_values = {{
              {Pss2aInitialValues::output, "p.u.", "Limited stabilizer signal"},
              {Pss2aInitialValues::speed, "p.u.", "Machine speed deviation"},
              {Pss2aInitialValues::pelec, "p.u.", "Machine electrical power"},
          }},
      };

      static_assert(PSS2A_MANIFEST.complete());
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
