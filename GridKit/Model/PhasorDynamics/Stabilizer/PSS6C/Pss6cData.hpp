/**
 * @file Pss6cData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the PSS6C stabilizer model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      /// Parameter keys for the PSS6C stabilizer model.
      enum class Pss6cParameters : size_t
      {
        mva,             ///< \f$S^\mathrm{mach}\f$ Machine power base
        Ks1,             ///< \f$K_{S1}\f$ Power lag gain
        T1,              ///< \f$T_1\f$ Power transducer time constant
        T3,              ///< \f$T_3\f$ Power lag time constant
        Ks2,             ///< \f$K_{S2}\f$ Speed transducer gain
        Macc,            ///< \f$M_\mathrm{acc}\f$ Speed derivative gain, twice the inertia constant
        T2,              ///< \f$T_2\f$ Speed transducer time constant
        T4,              ///< \f$T_4\f$ Speed derivative time constant
        Td,              ///< \f$T_D\f$ Washout time constant
        K0,              ///< \f$K_0\f$ Gain of the chain input
        K1,              ///< \f$K_1\f$ Gain of the first integrator
        K2,              ///< \f$K_2\f$ Gain of the second integrator
        K3,              ///< \f$K_3\f$ Gain of the third integrator
        K4,              ///< \f$K_4\f$ Gain of the fourth integrator
        Ki3,             ///< \f$K_{i3}\f$ Third integrator input gain
        Ki4,             ///< \f$K_{i4}\f$ Fourth integrator input gain
        Ks,              ///< \f$K_S\f$ Main gain
        Ti1,             ///< \f$T_{i1}\f$ First integrator time constant
        Ti2,             ///< \f$T_{i2}\f$ Second integrator time constant
        Ti3,             ///< \f$T_{i3}\f$ Third integrator time constant
        Ti4,             ///< \f$T_{i4}\f$ Fourth integrator time constant
        Vsi1max,         ///< \f$V_\mathrm{SI1}^{\max}\f$ Maximum power input
        Vsi1min,         ///< \f$V_\mathrm{SI1}^{\min}\f$ Minimum power input
        Vsi2max,         ///< \f$V_\mathrm{SI2}^{\max}\f$ Maximum speed input
        Vsi2min,         ///< \f$V_\mathrm{SI2}^{\min}\f$ Minimum speed input
        VSTmax,          ///< \f$V_\mathrm{ST}^{\max}\f$ Maximum stabilizer output
        VSTmin,          ///< \f$V_\mathrm{ST}^{\min}\f$ Minimum stabilizer output
        PSSActivation,   ///< \f$P_\mathrm{PSS}^\mathrm{on}\f$ Electrical power above which the output is active
        PSSDeactivation, ///< \f$P_\mathrm{PSS}^\mathrm{off}\f$ Electrical power below which the output is zero
        Tpgfilt,         ///< \f$T_\mathrm{pg}\f$ Output logic power filter time constant
      };

      /// Buses for the PSS6C stabilizer model.
      enum class Pss6cBuses : size_t
      {
      };

      /// Signal inputs for the PSS6C stabilizer model.
      enum class Pss6cSignalInputs : size_t
      {
        speed, ///< Required machine speed deviation signal ID
        pelec, ///< Required machine electrical power signal ID
      };

      /// Signal outputs for the PSS6C stabilizer model.
      enum class Pss6cSignalOutputs : size_t
      {
        output, ///< Optional limited stabilizer signal signal ID
      };

      /// Variables available through the monitor interface.
      enum class Pss6cMonitorableVariables : size_t
      {
        vss, ///< Limited stabilizer signal
      };

      /// Initial values for the PSS6C stabilizer model.
      enum class Pss6cInitialValues : size_t
      {
        output, ///< Limited stabilizer signal
        speed,  ///< Machine speed deviation
        pelec,  ///< Machine electrical power
      };

      /**
       * @brief Model data for PSS6C: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Pss6c
       */
      template <typename real_type, typename index_type>
      using Pss6cData =
          ComponentData<real_type,
                        index_type,
                        Pss6cParameters,
                        Pss6cBuses,
                        Pss6cSignalInputs,
                        Pss6cSignalOutputs,
                        Pss6cMonitorableVariables,
                        Pss6cInitialValues>;

      /// Type of the manifest of the PSS6C data
      using Pss6cManifest = ComponentManifest<Pss6cParameters,
                                              Pss6cBuses,
                                              Pss6cSignalInputs,
                                              Pss6cSignalOutputs,
                                              Pss6cMonitorableVariables,
                                              Pss6cInitialValues>;

      /// Units, symbols and descriptions of the PSS6C data
      inline constexpr Pss6cManifest PSS6C_MANIFEST{
          .class_name     = "Pss6c",
          .description    = "IEEE PSS6C dual-input stabilizer model",
          .parameters     = {{
              {Pss6cParameters::mva, "MVA", "S^\\mathrm{mach}", "Machine power base"},
              {Pss6cParameters::Ks1, "p.u.", "K_{S1}", "Power lag gain"},
              {Pss6cParameters::T1, "s", "T_1", "Power transducer time constant"},
              {Pss6cParameters::T3, "s", "T_3", "Power lag time constant"},
              {Pss6cParameters::Ks2, "p.u.", "K_{S2}", "Speed transducer gain"},
              {Pss6cParameters::Macc, "s", "M_\\mathrm{acc}", "Speed derivative gain, twice the inertia constant"},
              {Pss6cParameters::T2, "s", "T_2", "Speed transducer time constant"},
              {Pss6cParameters::T4, "s", "T_4", "Speed derivative time constant"},
              {Pss6cParameters::Td, "s", "T_D", "Washout time constant"},
              {Pss6cParameters::K0, "p.u.", "K_0", "Gain of the chain input"},
              {Pss6cParameters::K1, "p.u.", "K_1", "Gain of the first integrator"},
              {Pss6cParameters::K2, "p.u.", "K_2", "Gain of the second integrator"},
              {Pss6cParameters::K3, "p.u.", "K_3", "Gain of the third integrator"},
              {Pss6cParameters::K4, "p.u.", "K_4", "Gain of the fourth integrator"},
              {Pss6cParameters::Ki3, "p.u.", "K_{i3}", "Third integrator input gain"},
              {Pss6cParameters::Ki4, "p.u.", "K_{i4}", "Fourth integrator input gain"},
              {Pss6cParameters::Ks, "p.u.", "K_S", "Main gain"},
              {Pss6cParameters::Ti1, "s", "T_{i1}", "First integrator time constant"},
              {Pss6cParameters::Ti2, "s", "T_{i2}", "Second integrator time constant"},
              {Pss6cParameters::Ti3, "s", "T_{i3}", "Third integrator time constant"},
              {Pss6cParameters::Ti4, "s", "T_{i4}", "Fourth integrator time constant"},
              {Pss6cParameters::Vsi1max, "p.u.", "V_\\mathrm{SI1}^{\\max}", "Maximum power input"},
              {Pss6cParameters::Vsi1min, "p.u.", "V_\\mathrm{SI1}^{\\min}", "Minimum power input"},
              {Pss6cParameters::Vsi2max, "p.u.", "V_\\mathrm{SI2}^{\\max}", "Maximum speed input"},
              {Pss6cParameters::Vsi2min, "p.u.", "V_\\mathrm{SI2}^{\\min}", "Minimum speed input"},
              {Pss6cParameters::VSTmax, "p.u.", "V_\\mathrm{ST}^{\\max}", "Maximum stabilizer output"},
              {Pss6cParameters::VSTmin, "p.u.", "V_\\mathrm{ST}^{\\min}", "Minimum stabilizer output"},
              {Pss6cParameters::PSSActivation, "MW", "P_\\mathrm{PSS}^\\mathrm{on}", "Electrical power above which the output is active"},
              {Pss6cParameters::PSSDeactivation, "MW", "P_\\mathrm{PSS}^\\mathrm{off}", "Electrical power below which the output is zero"},
              {Pss6cParameters::Tpgfilt, "s", "T_\\mathrm{pg}", "Output logic power filter time constant"},
          }},
          .buses          = {},
          .inputs         = {{
              {Pss6cSignalInputs::speed, "Machine speed deviation"},
              {Pss6cSignalInputs::pelec, "Machine electrical power, system base"},
          }},
          .outputs        = {{
              {Pss6cSignalOutputs::output, "Limited stabilizer signal"},
          }},
          .monitors       = {{
              {Pss6cMonitorableVariables::vss, "p.u.", "Limited stabilizer signal"},
          }},
          .initial_values = {{
              {Pss6cInitialValues::output, "p.u.", "Limited stabilizer signal"},
              {Pss6cInitialValues::speed, "p.u.", "Machine speed deviation"},
              {Pss6cInitialValues::pelec, "p.u.", "Machine electrical power"},
          }},
      };

      static_assert(PSS6C_MANIFEST.complete());
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
