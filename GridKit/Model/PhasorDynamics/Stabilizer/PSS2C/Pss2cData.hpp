/**
 * @file Pss2cData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the PSS2C stabilizer model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      /// Parameter keys for the PSS2C stabilizer model.
      enum class Pss2cParameters : size_t
      {
        mva,             ///< \f$S^\mathrm{mach}\f$ Machine power base
        M,               ///< \f$M\f$ Ramp-tracking filter denominator exponent
        N,               ///< \f$N\f$ Ramp-tracking filter exponent
        Tw1,             ///< \f$T_{W1}\f$ First washout time constant of the speed input
        Tw2,             ///< \f$T_{W2}\f$ Second washout time constant of the speed input
        T6,              ///< \f$T_6\f$ Speed transducer time constant
        Tw3,             ///< \f$T_{W3}\f$ First washout time constant of the power input
        Tw4,             ///< \f$T_{W4}\f$ Second washout time constant of the power input
        T7,              ///< \f$T_7\f$ Power transducer time constant
        Ks2,             ///< \f$K_{S2}\f$ Power transducer gain
        Ks3,             ///< \f$K_{S3}\f$ Power gain into the ramp-tracking filter
        T8,              ///< \f$T_8\f$ Ramp-tracking filter lead time constant
        T9,              ///< \f$T_9\f$ Ramp-tracking filter lag time constant
        Ks1,             ///< \f$K_{S1}\f$ Stabilizer gain
        T1,              ///< \f$T_1\f$ First lead-lag numerator time constant
        T2,              ///< \f$T_2\f$ First lead-lag denominator time constant
        T3,              ///< \f$T_3\f$ Second lead-lag numerator time constant
        T4,              ///< \f$T_4\f$ Second lead-lag denominator time constant
        T10,             ///< \f$T_{10}\f$ Third lead-lag numerator time constant
        T11,             ///< \f$T_{11}\f$ Third lead-lag denominator time constant
        Vsi1max,         ///< \f$V_\mathrm{SI1}^{\max}\f$ Maximum speed input
        Vsi1min,         ///< \f$V_\mathrm{SI1}^{\min}\f$ Minimum speed input
        Vsi2max,         ///< \f$V_\mathrm{SI2}^{\max}\f$ Maximum power input
        Vsi2min,         ///< \f$V_\mathrm{SI2}^{\min}\f$ Minimum power input
        Vstmax,          ///< \f$V_\mathrm{ST}^{\max}\f$ Maximum stabilizer output
        Vstmin,          ///< \f$V_\mathrm{ST}^{\min}\f$ Minimum stabilizer output
        T12,             ///< \f$T_{12}\f$ Fourth lead-lag numerator time constant
        T13,             ///< \f$T_{13}\f$ Fourth lead-lag denominator time constant
        PSSActivation,   ///< \f$P_\mathrm{PSS}^\mathrm{on}\f$ Electrical power above which the output is active
        PSSDeactivation, ///< \f$P_\mathrm{PSS}^\mathrm{off}\f$ Electrical power below which the output is zero
        Tpgfilt,         ///< \f$T_\mathrm{pg}\f$ Output logic power filter time constant
      };

      /// Buses for the PSS2C stabilizer model.
      enum class Pss2cBuses : size_t
      {
      };

      /// Signal inputs for the PSS2C stabilizer model.
      enum class Pss2cSignalInputs : size_t
      {
        speed, ///< Required machine speed deviation signal ID
        pelec, ///< Required machine electrical power signal ID
      };

      /// Signal outputs for the PSS2C stabilizer model.
      enum class Pss2cSignalOutputs : size_t
      {
        output, ///< Optional limited stabilizer signal signal ID
      };

      /// Variables available through the monitor interface.
      enum class Pss2cMonitorableVariables : size_t
      {
        vss, ///< Limited stabilizer signal
        vrt, ///< Ramp-tracking filter output
      };

      /// Initial values for the PSS2C stabilizer model.
      enum class Pss2cInitialValues : size_t
      {
        output, ///< Limited stabilizer signal
        speed,  ///< Machine speed deviation
        pelec,  ///< Machine electrical power
      };

      /**
       * @brief Model data for PSS2C: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Pss2c
       */
      template <typename real_type, typename index_type>
      using Pss2cData =
          ComponentData<real_type,
                        index_type,
                        Pss2cParameters,
                        Pss2cBuses,
                        Pss2cSignalInputs,
                        Pss2cSignalOutputs,
                        Pss2cMonitorableVariables,
                        Pss2cInitialValues>;

      /// Type of the manifest of the PSS2C data
      using Pss2cManifest = ComponentManifest<Pss2cParameters,
                                              Pss2cBuses,
                                              Pss2cSignalInputs,
                                              Pss2cSignalOutputs,
                                              Pss2cMonitorableVariables,
                                              Pss2cInitialValues>;

      /// Units, symbols and descriptions of the PSS2C data
      inline constexpr Pss2cManifest PSS2C_MANIFEST{
          .class_name     = "Pss2c",
          .description    = "IEEE PSS2C dual-input stabilizer model",
          .parameters     = {{
              {Pss2cParameters::mva, "MVA", "S^\\mathrm{mach}", "Machine power base"},
              {Pss2cParameters::M, "integer", "M", "Ramp-tracking filter denominator exponent"},
              {Pss2cParameters::N, "integer", "N", "Ramp-tracking filter exponent"},
              {Pss2cParameters::Tw1, "s", "T_{W1}", "First washout time constant of the speed input"},
              {Pss2cParameters::Tw2, "s", "T_{W2}", "Second washout time constant of the speed input"},
              {Pss2cParameters::T6, "s", "T_6", "Speed transducer time constant"},
              {Pss2cParameters::Tw3, "s", "T_{W3}", "First washout time constant of the power input"},
              {Pss2cParameters::Tw4, "s", "T_{W4}", "Second washout time constant of the power input"},
              {Pss2cParameters::T7, "s", "T_7", "Power transducer time constant"},
              {Pss2cParameters::Ks2, "p.u.", "K_{S2}", "Power transducer gain"},
              {Pss2cParameters::Ks3, "p.u.", "K_{S3}", "Power gain into the ramp-tracking filter"},
              {Pss2cParameters::T8, "s", "T_8", "Ramp-tracking filter lead time constant"},
              {Pss2cParameters::T9, "s", "T_9", "Ramp-tracking filter lag time constant"},
              {Pss2cParameters::Ks1, "p.u.", "K_{S1}", "Stabilizer gain"},
              {Pss2cParameters::T1, "s", "T_1", "First lead-lag numerator time constant"},
              {Pss2cParameters::T2, "s", "T_2", "First lead-lag denominator time constant"},
              {Pss2cParameters::T3, "s", "T_3", "Second lead-lag numerator time constant"},
              {Pss2cParameters::T4, "s", "T_4", "Second lead-lag denominator time constant"},
              {Pss2cParameters::T10, "s", "T_{10}", "Third lead-lag numerator time constant"},
              {Pss2cParameters::T11, "s", "T_{11}", "Third lead-lag denominator time constant"},
              {Pss2cParameters::Vsi1max, "p.u.", "V_\\mathrm{SI1}^{\\max}", "Maximum speed input"},
              {Pss2cParameters::Vsi1min, "p.u.", "V_\\mathrm{SI1}^{\\min}", "Minimum speed input"},
              {Pss2cParameters::Vsi2max, "p.u.", "V_\\mathrm{SI2}^{\\max}", "Maximum power input"},
              {Pss2cParameters::Vsi2min, "p.u.", "V_\\mathrm{SI2}^{\\min}", "Minimum power input"},
              {Pss2cParameters::Vstmax, "p.u.", "V_\\mathrm{ST}^{\\max}", "Maximum stabilizer output"},
              {Pss2cParameters::Vstmin, "p.u.", "V_\\mathrm{ST}^{\\min}", "Minimum stabilizer output"},
              {Pss2cParameters::T12, "s", "T_{12}", "Fourth lead-lag numerator time constant"},
              {Pss2cParameters::T13, "s", "T_{13}", "Fourth lead-lag denominator time constant"},
              {Pss2cParameters::PSSActivation, "MW", "P_\\mathrm{PSS}^\\mathrm{on}", "Electrical power above which the output is active"},
              {Pss2cParameters::PSSDeactivation, "MW", "P_\\mathrm{PSS}^\\mathrm{off}", "Electrical power below which the output is zero"},
              {Pss2cParameters::Tpgfilt, "s", "T_\\mathrm{pg}", "Output logic power filter time constant"},
          }},
          .buses          = {},
          .inputs         = {{
              {Pss2cSignalInputs::speed, "Machine speed deviation"},
              {Pss2cSignalInputs::pelec, "Machine electrical power, system base"},
          }},
          .outputs        = {{
              {Pss2cSignalOutputs::output, "Limited stabilizer signal"},
          }},
          .monitors       = {{
              {Pss2cMonitorableVariables::vss, "p.u.", "Limited stabilizer signal"},
              {Pss2cMonitorableVariables::vrt, "p.u.", "Ramp-tracking filter output"},
          }},
          .initial_values = {{
              {Pss2cInitialValues::output, "p.u.", "Limited stabilizer signal"},
              {Pss2cInitialValues::speed, "p.u.", "Machine speed deviation"},
              {Pss2cInitialValues::pelec, "p.u.", "Machine electrical power"},
          }},
      };

      static_assert(PSS2C_MANIFEST.complete());
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
