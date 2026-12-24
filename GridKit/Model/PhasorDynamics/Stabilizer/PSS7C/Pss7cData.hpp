/**
 * @file Pss7cData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the PSS7C stabilizer model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      /// Parameter keys for the PSS7C stabilizer model.
      enum class Pss7cParameters : size_t
      {
        mva,             ///< \f$S^\mathrm{mach}\f$ Machine power base
        M,               ///< \f$M\f$ Ramp-tracking filter denominator exponent
        N,               ///< \f$N\f$ Ramp-tracking filter exponent
        Ks1,             ///< \f$K_{S1}\f$ Stabilizer gain
        Ks2,             ///< \f$K_{S2}\f$ Power transducer gain
        Ks3,             ///< \f$K_{S3}\f$ Power gain into the ramp-tracking filter
        T6,              ///< \f$T_6\f$ Speed transducer time constant
        T7,              ///< \f$T_7\f$ Power transducer time constant
        Tw1,             ///< \f$T_{W1}\f$ First washout time constant of the speed input
        Tw2,             ///< \f$T_{W2}\f$ Second washout time constant of the speed input
        Tw3,             ///< \f$T_{W3}\f$ First washout time constant of the power input
        Tw4,             ///< \f$T_{W4}\f$ Second washout time constant of the power input
        T8,              ///< \f$T_8\f$ Ramp-tracking filter lead time constant
        T9,              ///< \f$T_9\f$ Ramp-tracking filter lag time constant
        K0,              ///< \f$K_0\f$ Gain of the chain input
        K1,              ///< \f$K_1\f$ Gain of the first integrator
        K2,              ///< \f$K_2\f$ Gain of the second integrator
        K3,              ///< \f$K_3\f$ Gain of the third integrator
        K4,              ///< \f$K_4\f$ Gain of the fourth integrator
        Ki3,             ///< \f$K_{i3}\f$ Third integrator input gain
        Ki4,             ///< \f$K_{i4}\f$ Fourth integrator input gain
        Ti1,             ///< \f$T_{i1}\f$ First integrator time constant
        Ti2,             ///< \f$T_{i2}\f$ Second integrator time constant
        Ti3,             ///< \f$T_{i3}\f$ Third integrator time constant
        Ti4,             ///< \f$T_{i4}\f$ Fourth integrator time constant
        Vsi1max,         ///< \f$V_\mathrm{SI1}^{\max}\f$ Maximum speed input
        Vsi1min,         ///< \f$V_\mathrm{SI1}^{\min}\f$ Minimum speed input
        Vsi2max,         ///< \f$V_\mathrm{SI2}^{\max}\f$ Maximum power input
        Vsi2min,         ///< \f$V_\mathrm{SI2}^{\min}\f$ Minimum power input
        VSTmax,          ///< \f$V_\mathrm{ST}^{\max}\f$ Maximum stabilizer output
        VSTmin,          ///< \f$V_\mathrm{ST}^{\min}\f$ Minimum stabilizer output
        PSSActivation,   ///< \f$P_\mathrm{PSS}^\mathrm{on}\f$ Electrical power above which the output is active
        PSSDeactivation, ///< \f$P_\mathrm{PSS}^\mathrm{off}\f$ Electrical power below which the output is zero
        Tpgfilt,         ///< \f$T_\mathrm{pg}\f$ Output logic power filter time constant
      };

      /// Buses for the PSS7C stabilizer model.
      enum class Pss7cBuses : size_t
      {
      };

      /// Signal inputs for the PSS7C stabilizer model.
      enum class Pss7cSignalInputs : size_t
      {
        speed, ///< Required machine speed deviation signal ID
        pelec, ///< Required machine electrical power signal ID
      };

      /// Signal outputs for the PSS7C stabilizer model.
      enum class Pss7cSignalOutputs : size_t
      {
        output, ///< Optional limited stabilizer signal signal ID
      };

      /// Variables available through the monitor interface.
      enum class Pss7cMonitorableVariables : size_t
      {
        vss, ///< Limited stabilizer signal
        vrt, ///< Ramp-tracking filter output
      };

      /// Initial values for the PSS7C stabilizer model.
      enum class Pss7cInitialValues : size_t
      {
        output, ///< Limited stabilizer signal
        speed,  ///< Machine speed deviation
        pelec,  ///< Machine electrical power
      };

      /**
       * @brief Model data for PSS7C: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Pss7c
       */
      template <typename real_type, typename index_type>
      using Pss7cData =
          ComponentData<real_type,
                        index_type,
                        Pss7cParameters,
                        Pss7cBuses,
                        Pss7cSignalInputs,
                        Pss7cSignalOutputs,
                        Pss7cMonitorableVariables,
                        Pss7cInitialValues>;

      /// Type of the manifest of the PSS7C data
      using Pss7cManifest = ComponentManifest<Pss7cParameters,
                                              Pss7cBuses,
                                              Pss7cSignalInputs,
                                              Pss7cSignalOutputs,
                                              Pss7cMonitorableVariables,
                                              Pss7cInitialValues>;

      /// Units, symbols and descriptions of the PSS7C data
      inline constexpr Pss7cManifest PSS7C_MANIFEST{
          .class_name     = "Pss7c",
          .description    = "IEEE PSS7C dual-input stabilizer model",
          .parameters     = {{
              {Pss7cParameters::mva, "MVA", "S^\\mathrm{mach}", "Machine power base"},
              {Pss7cParameters::M, "integer", "M", "Ramp-tracking filter denominator exponent"},
              {Pss7cParameters::N, "integer", "N", "Ramp-tracking filter exponent"},
              {Pss7cParameters::Ks1, "p.u.", "K_{S1}", "Stabilizer gain"},
              {Pss7cParameters::Ks2, "p.u.", "K_{S2}", "Power transducer gain"},
              {Pss7cParameters::Ks3, "p.u.", "K_{S3}", "Power gain into the ramp-tracking filter"},
              {Pss7cParameters::T6, "s", "T_6", "Speed transducer time constant"},
              {Pss7cParameters::T7, "s", "T_7", "Power transducer time constant"},
              {Pss7cParameters::Tw1, "s", "T_{W1}", "First washout time constant of the speed input"},
              {Pss7cParameters::Tw2, "s", "T_{W2}", "Second washout time constant of the speed input"},
              {Pss7cParameters::Tw3, "s", "T_{W3}", "First washout time constant of the power input"},
              {Pss7cParameters::Tw4, "s", "T_{W4}", "Second washout time constant of the power input"},
              {Pss7cParameters::T8, "s", "T_8", "Ramp-tracking filter lead time constant"},
              {Pss7cParameters::T9, "s", "T_9", "Ramp-tracking filter lag time constant"},
              {Pss7cParameters::K0, "p.u.", "K_0", "Gain of the chain input"},
              {Pss7cParameters::K1, "p.u.", "K_1", "Gain of the first integrator"},
              {Pss7cParameters::K2, "p.u.", "K_2", "Gain of the second integrator"},
              {Pss7cParameters::K3, "p.u.", "K_3", "Gain of the third integrator"},
              {Pss7cParameters::K4, "p.u.", "K_4", "Gain of the fourth integrator"},
              {Pss7cParameters::Ki3, "p.u.", "K_{i3}", "Third integrator input gain"},
              {Pss7cParameters::Ki4, "p.u.", "K_{i4}", "Fourth integrator input gain"},
              {Pss7cParameters::Ti1, "s", "T_{i1}", "First integrator time constant"},
              {Pss7cParameters::Ti2, "s", "T_{i2}", "Second integrator time constant"},
              {Pss7cParameters::Ti3, "s", "T_{i3}", "Third integrator time constant"},
              {Pss7cParameters::Ti4, "s", "T_{i4}", "Fourth integrator time constant"},
              {Pss7cParameters::Vsi1max, "p.u.", "V_\\mathrm{SI1}^{\\max}", "Maximum speed input"},
              {Pss7cParameters::Vsi1min, "p.u.", "V_\\mathrm{SI1}^{\\min}", "Minimum speed input"},
              {Pss7cParameters::Vsi2max, "p.u.", "V_\\mathrm{SI2}^{\\max}", "Maximum power input"},
              {Pss7cParameters::Vsi2min, "p.u.", "V_\\mathrm{SI2}^{\\min}", "Minimum power input"},
              {Pss7cParameters::VSTmax, "p.u.", "V_\\mathrm{ST}^{\\max}", "Maximum stabilizer output"},
              {Pss7cParameters::VSTmin, "p.u.", "V_\\mathrm{ST}^{\\min}", "Minimum stabilizer output"},
              {Pss7cParameters::PSSActivation, "MW", "P_\\mathrm{PSS}^\\mathrm{on}", "Electrical power above which the output is active"},
              {Pss7cParameters::PSSDeactivation, "MW", "P_\\mathrm{PSS}^\\mathrm{off}", "Electrical power below which the output is zero"},
              {Pss7cParameters::Tpgfilt, "s", "T_\\mathrm{pg}", "Output logic power filter time constant"},
          }},
          .buses          = {},
          .inputs         = {{
              {Pss7cSignalInputs::speed, "Machine speed deviation"},
              {Pss7cSignalInputs::pelec, "Machine electrical power, system base"},
          }},
          .outputs        = {{
              {Pss7cSignalOutputs::output, "Limited stabilizer signal"},
          }},
          .monitors       = {{
              {Pss7cMonitorableVariables::vss, "p.u.", "Limited stabilizer signal"},
              {Pss7cMonitorableVariables::vrt, "p.u.", "Ramp-tracking filter output"},
          }},
          .initial_values = {{
              {Pss7cInitialValues::output, "p.u.", "Limited stabilizer signal"},
              {Pss7cInitialValues::speed, "p.u.", "Machine speed deviation"},
              {Pss7cInitialValues::pelec, "p.u.", "Machine electrical power"},
          }},
      };

      static_assert(PSS7C_MANIFEST.complete());
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
