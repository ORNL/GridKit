/**
 * @file PsssbData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the PSSSB stabilizer model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      /// Parameter keys for the PSSSB stabilizer model.
      enum class PsssbParameters : size_t
      {
        mva,     ///< \f$S^\mathrm{mach}\f$ Machine power base
        M,       ///< \f$M\f$ Ramp-tracking filter denominator exponent
        N,       ///< \f$N\f$ Ramp-tracking filter exponent
        Tw1,     ///< \f$T_{W1}\f$ First washout time constant of the speed input
        Tw2,     ///< \f$T_{W2}\f$ Second washout time constant of the speed input
        Tw3,     ///< \f$T_{W3}\f$ First washout time constant of the power input
        Tw4,     ///< \f$T_{W4}\f$ Second washout time constant of the power input
        T6,      ///< \f$T_6\f$ Speed transducer time constant
        T7,      ///< \f$T_7\f$ Power transducer time constant
        Ks2,     ///< \f$K_{S2}\f$ Power transducer gain
        Ks3,     ///< \f$K_{S3}\f$ Power gain into the ramp-tracking filter
        Ks4,     ///< \f$K_{S4}\f$ Power gain after the ramp-tracking filter
        T8,      ///< \f$T_8\f$ Ramp-tracking filter lead time constant
        T9,      ///< \f$T_9\f$ Ramp-tracking filter lag time constant
        Ks1,     ///< \f$K_{S1}\f$ Stabilizer gain
        T1,      ///< \f$T_1\f$ First lead-lag numerator time constant
        T2,      ///< \f$T_2\f$ First lead-lag denominator time constant
        T3,      ///< \f$T_3\f$ Second lead-lag numerator time constant
        T4,      ///< \f$T_4\f$ Second lead-lag denominator time constant
        Vstmax,  ///< \f$V_\mathrm{ST}^{\max}\f$ Maximum stabilizer output
        Vstmin,  ///< \f$V_\mathrm{ST}^{\min}\f$ Minimum stabilizer output
        Sw1,     ///< \f$s_\mathrm{sw}\f$ Voltage boost switch
        Td1,     ///< \f$T_{d1}\f$ Voltage boost lag time constant
        Td2,     ///< \f$T_{d2}\f$ Voltage boost washout time constant
        Vtl,     ///< \f$V_\mathrm{tl}\f$ Voltage boost upper limit
        Vk,      ///< \f$V_K\f$ Voltage boost signal magnitude
        Vcutoff, ///< \f$V_\mathrm{cutoff}\f$ Terminal voltage deviation above which the output is zero
      };

      /// Buses for the PSSSB stabilizer model.
      enum class PsssbBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the PSSSB stabilizer model.
      enum class PsssbSignalInputs : size_t
      {
        speed, ///< Required machine speed deviation signal ID
        pelec, ///< Required machine electrical power signal ID
        boost, ///< Optional voltage boost switch position signal ID
      };

      /// Signal outputs for the PSSSB stabilizer model.
      enum class PsssbSignalOutputs : size_t
      {
        output, ///< Optional limited stabilizer signal signal ID
      };

      /// Variables available through the monitor interface.
      enum class PsssbMonitorableVariables : size_t
      {
        vss, ///< Limited stabilizer signal
        vrt, ///< Ramp-tracking filter output
      };

      /// Initial values for the PSSSB stabilizer model.
      enum class PsssbInitialValues : size_t
      {
        output, ///< Limited stabilizer signal
        speed,  ///< Machine speed deviation
        pelec,  ///< Machine electrical power
        boost,  ///< Voltage boost switch position
      };

      /**
       * @brief Model data for PSSSB: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Psssb
       */
      template <typename real_type, typename index_type>
      using PsssbData =
          ComponentData<real_type,
                        index_type,
                        PsssbParameters,
                        PsssbBuses,
                        PsssbSignalInputs,
                        PsssbSignalOutputs,
                        PsssbMonitorableVariables,
                        PsssbInitialValues>;

      /// Type of the manifest of the PSSSB data
      using PsssbManifest = ComponentManifest<PsssbParameters,
                                              PsssbBuses,
                                              PsssbSignalInputs,
                                              PsssbSignalOutputs,
                                              PsssbMonitorableVariables,
                                              PsssbInitialValues>;

      /// Units, symbols and descriptions of the PSSSB data
      inline constexpr PsssbManifest PSSSB_MANIFEST{
          .class_name     = "Psssb",
          .description    = "IEEE PSS2A stabilizer model with voltage boost and voltage cutoff",
          .parameters     = {{
              {PsssbParameters::mva, "MVA", "S^\\mathrm{mach}", "Machine power base"},
              {PsssbParameters::M, "integer", "M", "Ramp-tracking filter denominator exponent"},
              {PsssbParameters::N, "integer", "N", "Ramp-tracking filter exponent"},
              {PsssbParameters::Tw1, "s", "T_{W1}", "First washout time constant of the speed input"},
              {PsssbParameters::Tw2, "s", "T_{W2}", "Second washout time constant of the speed input"},
              {PsssbParameters::Tw3, "s", "T_{W3}", "First washout time constant of the power input"},
              {PsssbParameters::Tw4, "s", "T_{W4}", "Second washout time constant of the power input"},
              {PsssbParameters::T6, "s", "T_6", "Speed transducer time constant"},
              {PsssbParameters::T7, "s", "T_7", "Power transducer time constant"},
              {PsssbParameters::Ks2, "p.u.", "K_{S2}", "Power transducer gain"},
              {PsssbParameters::Ks3, "p.u.", "K_{S3}", "Power gain into the ramp-tracking filter"},
              {PsssbParameters::Ks4, "p.u.", "K_{S4}", "Power gain after the ramp-tracking filter"},
              {PsssbParameters::T8, "s", "T_8", "Ramp-tracking filter lead time constant"},
              {PsssbParameters::T9, "s", "T_9", "Ramp-tracking filter lag time constant"},
              {PsssbParameters::Ks1, "p.u.", "K_{S1}", "Stabilizer gain"},
              {PsssbParameters::T1, "s", "T_1", "First lead-lag numerator time constant"},
              {PsssbParameters::T2, "s", "T_2", "First lead-lag denominator time constant"},
              {PsssbParameters::T3, "s", "T_3", "Second lead-lag numerator time constant"},
              {PsssbParameters::T4, "s", "T_4", "Second lead-lag denominator time constant"},
              {PsssbParameters::Vstmax, "p.u.", "V_\\mathrm{ST}^{\\max}", "Maximum stabilizer output"},
              {PsssbParameters::Vstmin, "p.u.", "V_\\mathrm{ST}^{\\min}", "Minimum stabilizer output"},
              {PsssbParameters::Sw1, "boolean", "s_\\mathrm{sw}", "Voltage boost switch"},
              {PsssbParameters::Td1, "s", "T_{d1}", "Voltage boost lag time constant"},
              {PsssbParameters::Td2, "s", "T_{d2}", "Voltage boost washout time constant"},
              {PsssbParameters::Vtl, "p.u.", "V_\\mathrm{tl}", "Voltage boost upper limit"},
              {PsssbParameters::Vk, "p.u.", "V_K", "Voltage boost signal magnitude"},
              {PsssbParameters::Vcutoff, "p.u.", "V_\\mathrm{cutoff}", "Terminal voltage deviation above which the output is zero"},
          }},
          .buses          = {{
              {PsssbBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {PsssbSignalInputs::speed, "Machine speed deviation"},
              {PsssbSignalInputs::pelec, "Machine electrical power, system base"},
              {PsssbSignalInputs::boost, "Voltage boost switch position"},
          }},
          .outputs        = {{
              {PsssbSignalOutputs::output, "Limited stabilizer signal"},
          }},
          .monitors       = {{
              {PsssbMonitorableVariables::vss, "p.u.", "Limited stabilizer signal"},
              {PsssbMonitorableVariables::vrt, "p.u.", "Ramp-tracking filter output"},
          }},
          .initial_values = {{
              {PsssbInitialValues::output, "p.u.", "Limited stabilizer signal"},
              {PsssbInitialValues::speed, "p.u.", "Machine speed deviation"},
              {PsssbInitialValues::pelec, "p.u.", "Machine electrical power"},
              {PsssbInitialValues::boost, "-", "Voltage boost switch position"},
          }},
      };

      static_assert(PSSSB_MANIFEST.complete());
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
