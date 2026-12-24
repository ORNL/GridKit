/**
 * @file Pss2bData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the PSS2B stabilizer model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      /// Parameter keys for the PSS2B stabilizer model.
      enum class Pss2bParameters : size_t
      {
        mva,     ///< \f$S^\mathrm{mach}\f$ Machine power base
        M,       ///< \f$M\f$ Ramp-tracking filter denominator exponent
        N,       ///< \f$N\f$ Ramp-tracking filter exponent
        Tw1,     ///< \f$T_{W1}\f$ First washout time constant of the speed input
        Tw2,     ///< \f$T_{W2}\f$ Second washout time constant of the speed input
        T6,      ///< \f$T_6\f$ Speed transducer time constant
        Tw3,     ///< \f$T_{W3}\f$ First washout time constant of the power input
        Tw4,     ///< \f$T_{W4}\f$ Second washout time constant of the power input
        T7,      ///< \f$T_7\f$ Power transducer time constant
        Ks2,     ///< \f$K_{S2}\f$ Power transducer gain
        Ks3,     ///< \f$K_{S3}\f$ Power gain into the ramp-tracking filter
        T8,      ///< \f$T_8\f$ Ramp-tracking filter lead time constant
        T9,      ///< \f$T_9\f$ Ramp-tracking filter lag time constant
        Ks1,     ///< \f$K_{S1}\f$ Stabilizer gain
        T1,      ///< \f$T_1\f$ First lead-lag numerator time constant
        T2,      ///< \f$T_2\f$ First lead-lag denominator time constant
        T3,      ///< \f$T_3\f$ Second lead-lag numerator time constant
        T4,      ///< \f$T_4\f$ Second lead-lag denominator time constant
        T10,     ///< \f$T_{10}\f$ Third lead-lag numerator time constant
        T11,     ///< \f$T_{11}\f$ Third lead-lag denominator time constant
        Vsi1max, ///< \f$V_\mathrm{SI1}^{\max}\f$ Maximum speed input
        Vsi1min, ///< \f$V_\mathrm{SI1}^{\min}\f$ Minimum speed input
        Vsi2max, ///< \f$V_\mathrm{SI2}^{\max}\f$ Maximum power input
        Vsi2min, ///< \f$V_\mathrm{SI2}^{\min}\f$ Minimum power input
        Vstmax,  ///< \f$V_\mathrm{ST}^{\max}\f$ Maximum stabilizer output
        Vstmin,  ///< \f$V_\mathrm{ST}^{\min}\f$ Minimum stabilizer output
        A,       ///< \f$A\f$ Fourth lead-lag steady-state gain
        Ta,      ///< \f$T_A\f$ Fourth lead-lag numerator time constant
        Tb,      ///< \f$T_B\f$ Fourth lead-lag denominator time constant
        Ks4,     ///< \f$K_{S4}\f$ Power gain after the ramp-tracking filter
      };

      /// Buses for the PSS2B stabilizer model.
      enum class Pss2bBuses : size_t
      {
      };

      /// Signal inputs for the PSS2B stabilizer model.
      enum class Pss2bSignalInputs : size_t
      {
        speed, ///< Required machine speed deviation signal ID
        pelec, ///< Required machine electrical power signal ID
      };

      /// Signal outputs for the PSS2B stabilizer model.
      enum class Pss2bSignalOutputs : size_t
      {
        output, ///< Optional limited stabilizer signal signal ID
      };

      /// Variables available through the monitor interface.
      enum class Pss2bMonitorableVariables : size_t
      {
        vss, ///< Limited stabilizer signal
        vrt, ///< Ramp-tracking filter output
      };

      /// Initial values for the PSS2B stabilizer model.
      enum class Pss2bInitialValues : size_t
      {
        output, ///< Limited stabilizer signal
        speed,  ///< Machine speed deviation
        pelec,  ///< Machine electrical power
      };

      /**
       * @brief Model data for PSS2B: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Pss2b
       */
      template <typename real_type, typename index_type>
      using Pss2bData =
          ComponentData<real_type,
                        index_type,
                        Pss2bParameters,
                        Pss2bBuses,
                        Pss2bSignalInputs,
                        Pss2bSignalOutputs,
                        Pss2bMonitorableVariables,
                        Pss2bInitialValues>;

      /// Type of the manifest of the PSS2B data
      using Pss2bManifest = ComponentManifest<Pss2bParameters,
                                              Pss2bBuses,
                                              Pss2bSignalInputs,
                                              Pss2bSignalOutputs,
                                              Pss2bMonitorableVariables,
                                              Pss2bInitialValues>;

      /// Units, symbols and descriptions of the PSS2B data
      inline constexpr Pss2bManifest PSS2B_MANIFEST{
          .class_name     = "Pss2b",
          .description    = "IEEE PSS2B dual-input stabilizer model",
          .parameters     = {{
              {Pss2bParameters::mva, "MVA", "S^\\mathrm{mach}", "Machine power base"},
              {Pss2bParameters::M, "integer", "M", "Ramp-tracking filter denominator exponent"},
              {Pss2bParameters::N, "integer", "N", "Ramp-tracking filter exponent"},
              {Pss2bParameters::Tw1, "s", "T_{W1}", "First washout time constant of the speed input"},
              {Pss2bParameters::Tw2, "s", "T_{W2}", "Second washout time constant of the speed input"},
              {Pss2bParameters::T6, "s", "T_6", "Speed transducer time constant"},
              {Pss2bParameters::Tw3, "s", "T_{W3}", "First washout time constant of the power input"},
              {Pss2bParameters::Tw4, "s", "T_{W4}", "Second washout time constant of the power input"},
              {Pss2bParameters::T7, "s", "T_7", "Power transducer time constant"},
              {Pss2bParameters::Ks2, "p.u.", "K_{S2}", "Power transducer gain"},
              {Pss2bParameters::Ks3, "p.u.", "K_{S3}", "Power gain into the ramp-tracking filter"},
              {Pss2bParameters::T8, "s", "T_8", "Ramp-tracking filter lead time constant"},
              {Pss2bParameters::T9, "s", "T_9", "Ramp-tracking filter lag time constant"},
              {Pss2bParameters::Ks1, "p.u.", "K_{S1}", "Stabilizer gain"},
              {Pss2bParameters::T1, "s", "T_1", "First lead-lag numerator time constant"},
              {Pss2bParameters::T2, "s", "T_2", "First lead-lag denominator time constant"},
              {Pss2bParameters::T3, "s", "T_3", "Second lead-lag numerator time constant"},
              {Pss2bParameters::T4, "s", "T_4", "Second lead-lag denominator time constant"},
              {Pss2bParameters::T10, "s", "T_{10}", "Third lead-lag numerator time constant"},
              {Pss2bParameters::T11, "s", "T_{11}", "Third lead-lag denominator time constant"},
              {Pss2bParameters::Vsi1max, "p.u.", "V_\\mathrm{SI1}^{\\max}", "Maximum speed input"},
              {Pss2bParameters::Vsi1min, "p.u.", "V_\\mathrm{SI1}^{\\min}", "Minimum speed input"},
              {Pss2bParameters::Vsi2max, "p.u.", "V_\\mathrm{SI2}^{\\max}", "Maximum power input"},
              {Pss2bParameters::Vsi2min, "p.u.", "V_\\mathrm{SI2}^{\\min}", "Minimum power input"},
              {Pss2bParameters::Vstmax, "p.u.", "V_\\mathrm{ST}^{\\max}", "Maximum stabilizer output"},
              {Pss2bParameters::Vstmin, "p.u.", "V_\\mathrm{ST}^{\\min}", "Minimum stabilizer output"},
              {Pss2bParameters::A, "p.u.", "A", "Fourth lead-lag steady-state gain"},
              {Pss2bParameters::Ta, "s", "T_A", "Fourth lead-lag numerator time constant"},
              {Pss2bParameters::Tb, "s", "T_B", "Fourth lead-lag denominator time constant"},
              {Pss2bParameters::Ks4, "p.u.", "K_{S4}", "Power gain after the ramp-tracking filter"},
          }},
          .buses          = {},
          .inputs         = {{
              {Pss2bSignalInputs::speed, "Machine speed deviation"},
              {Pss2bSignalInputs::pelec, "Machine electrical power, system base"},
          }},
          .outputs        = {{
              {Pss2bSignalOutputs::output, "Limited stabilizer signal"},
          }},
          .monitors       = {{
              {Pss2bMonitorableVariables::vss, "p.u.", "Limited stabilizer signal"},
              {Pss2bMonitorableVariables::vrt, "p.u.", "Ramp-tracking filter output"},
          }},
          .initial_values = {{
              {Pss2bInitialValues::output, "p.u.", "Limited stabilizer signal"},
              {Pss2bInitialValues::speed, "p.u.", "Machine speed deviation"},
              {Pss2bInitialValues::pelec, "p.u.", "Machine electrical power"},
          }},
      };

      static_assert(PSS2B_MANIFEST.complete());
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
